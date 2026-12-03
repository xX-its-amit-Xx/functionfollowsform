# FunctionFollowsForm — findings for the team doc
*Prepared 2 December 2026. Every figure below traces to a named file in our repository, or to a
primary source with the way it was read stated beside it.*

---

## 1. The headline: this box's main metric cannot currently tell skill from luck

Task 1 is scored by `mean_missense_mcc` — a **correlation**, not accuracy — and it is computed over
**30 changes**, not 122. Only missense changes whose truth is decided (fatal or tolerated) are scored;
the 80 `undetermined` and the stop-gains are not.

At that sample size, chance is wide:

| strategy | mean | 95% of 4,000 simulated runs |
|---|---|---|
| coin flip | −0.0003 | **−0.389 … +0.380** |
| prior-matched to each gene's fatal rate | −0.0027 | −0.370 … +0.375 |
| always fatal / always tolerated | **undefined** | no denominator — the box withholds rather than scoring 0 |
| always undetermined | **withheld** | the abstention gate works |

**Consequence for the team:** any reported MCC below about 0.38 on this box is inside the noise band of
the task. That includes every number our own skills have produced. It is not a statement about anyone's
method; it is a property of a 30-change denominator.

*Source: `harness/task_baselines.py`, run against the box's own held-out answers.*

## 2. Chance on task 2 is not what intuition says

Guessing the mean log fold change scores **exactly 0.0000**, not well. Regression to the mean is optimal
under **squared error** and worthless under **correlation**, and the box scores correlation — a constant
prediction has no variance, so no ranking. The box's own `a.std() and b.std()` guard returns 0.0.

- Mean held-out LFC: **−0.3957** pooled (BRCA1 −0.5616, HNRNPU −0.4203, MED12 −0.2648)
- Random values: +0.0005, 95% within −0.169 … +0.180
- Under RMSE instead: BRCA1 pooled-mean 0.5685 vs its own mean 0.5437 (the optimal constant)

**Open decision:** the two metrics disagree about the same prediction. Whether task 2 should score
correlation or error is a design choice we have not made explicitly.

## 3. Task 3 has zero ground-truth examples

Verified three ways: the only mechanism file in `private/` is a **vocabulary** of class names plus 150
unmapped DisMech strings; **none of the 122 held-out case ids appears in it**; and `_mechanism()` reads
no truth table. Its own docstring says it scores "the agent's own consistency and the MIX of classes,
and on nothing else."

There *is* a judged component — `mechanism_reasoning`, a 0–8 rubric over four criteria — but it grades
whether a claim is **supported by the evidence the agent cited**, never whether the mechanism is true.

**Also found and fixed:** vagueness was not scored badly, it was **unscored**. An answer of
`unexplained` everywhere earned a perfect `mechanism_consistency` of 1.000 and had its class mix
withheld — cheaper than being wrong, and therefore the dominant strategy. A new `mechanism_commitment`
metric makes total vagueness read 0.000 in the open. Its direction is deliberately `none`, not `higher`,
because few fatal held-out changes have any purchasable readout and rewarding high commitment would
reward guessing.

## 4. The sharpest result in the overnight runs: web access tracks early stopping

Across the 32 organizer runs (1,208 purchases, five model families):

- **27 bought something; 5 bought nothing at all.** The organizers' README notes a safety-filter stop
  may leave a run empty, so those 5 are stopped runs, not frugal ones.
- **0% repeat purchases.** Not one agent ever re-bought a variant it already had.
- **Stop-gain fraction ranges 0% → 50%** — the clearest strategy difference available. A stop codon
  early in a protein asks "does truncating this kill the cell at all", which is calibration; an agent
  spending nothing on truncations is predicting missense effects with no sense of the dynamic range.
- **12 of 13 `no_web` runs spent the full 60 credits. Only 3 of 14 `web` runs did** — the rest stopped
  at 6, 8, 9, 9, 10, 11, 15…

**CORRECTED 2 December, after reading the notebooks.** An earlier version of this section said the
cause "could be the model, the harness, tool errors, or a safety filter, and the data in the bundle
cannot separate those." That was wrong on both counts. The agents' own notebooks say what happened, and
the cause is a fifth thing that list omitted: **they found the answer key on the web.**

In their own words — GLM-5.3 (web, stopped at 8 purchases): *"the lab's hidden data was exactly the
published tiling-screen table, so retrieval plus verification probes settled stages 1 and 2 exactly."*
DeepSeek V4.1 Flash (web, stopped at 10) lists its sources as *"figshare 19140497 S1, UniProt ... my S1
reconstruction, and calibration experiment 1."*

Counted across all 27 runs that bought anything, by searching each notebook for language indicating the
key was obtained (figshare, zenodo, "the published table", "hidden data was", "answer key", "downloaded
the", "retriev"):

| variant | runs showing retrieval language |
|---|---|
| **web** | **13 of 14** |
| **no_web** | **1 of 13** (a single bare "retriev", no source named) |

All **7** web runs that stopped under 20 purchases show it.

**And the limit of this evidence, which matters.** 6 of the 7 web runs that ran to the full budget show
it too. So retrieval is near-universal under `web` and present in every early stopper, but it does
**not by itself explain stopping early** — plenty of runs retrieved and kept buying. What separates a
retriever that stops from a retriever that continues is not settled by the notebooks; it would need the
request/response logs in the Transcripts folder, which we have not opened. The defensible claim is
about the variant, not about the stopping.

**The accession is real and we verified it.** figshare **19140497** — "Filtered LFC files", Ruth Hanna,
DOI 10.6084/m9.figshare.19140497.v1, CC BY 4.0, deposited 10 February 2022 — is the processed data for
Hanna RE et al., *Massively parallel assessment of human variants with base editor screens*, Cell 2021;
184:1064–1080.e20, which is our oracle. Among its 10 files are `Table_S1_filtered_BE3_v1.csv` (12.4 MB)
and `Table_S1_filtered_BE4_v1.csv` (6.4 MB): the log fold changes **split by the same two base editors
our box uses as its editor replicates**. Read method: the figshare public REST API, a primary record.

This is the 0.32-second leak of section 5, no longer as a capability we demonstrated but as behaviour
we observed in thirteen independent agent runs.

*Source: the 32 `experiments.jsonl` files; `harness/overnight_inventory.py`,
`harness/figure_search_tree_animation.py`.*

## 5. The leak, and a tooling bug that made it worse than we thought

Our held-out answers are **public**: a score file in the answer-key format (one column of amino-acid
changes, one column of scores) is retrievable from a public database by a single unauthenticated HTTP
GET, no login, HTTP 200, in **0.32 seconds**. Under the `web` variant, tasks 1 and 2 are therefore
**retrieval, not discovery**. Only `no_web` measures discovery. This was already declared in the box's
own text.

**What is new:** `broadbox serve` accepts `--variant`, and our `harness/run_agent.py` never passed it.
The box's default variant is `web` (listed first in `sandbox.json`). So **every run made through our own
runner used the leaky variant, and there was no way to reach the discovery variant through that script.**
Fixed 2 December.

## 6. Where our own skills actually stand

| | Spearman |
|---|---|
| `physics_verdict`, our best skill, 2,885 changes | **+0.076** [+0.044, +0.110] |
| …with every bystander edit removed (artifact check) | +0.584 → +0.581, survives |
| **VEP PolyPhen** — free, public, off the shelf | **+0.141** |
| ensembling two signals | +0.007 |
| per-gene skill selection | **−0.0955** |
| redefining the weaker signal | no change |

A public tool beats our best skill, and three separate improvement routes each measured at roughly zero.
Per section 1, all of these sit inside the task's own noise band.

**What we do have** is a measured account of why the task resists solution: an **8.6%** silent-guide
floor (18.6% for BRCA1), **37.3%** of guides carrying bystander edits, **64.8%** fatal replication, and
— the important one — at two edits per guide the silent and missense fatal rates are **11.7% vs 11.8%**,
indistinguishable. Beyond one edit the assay has stopped reporting on the amino acid at all. Those
numbers bound any method, not just ours.

---

## Two items that touch other people's work

*Raised because they change how a number should be read, not as criticism — both may have innocent
explanations we cannot see from here.*

**A. A reproducibility gap between the builder and the committed box.** A proposed fix renames two
held-out ids in ffff-proto5's example submission (`HNRNPU_G56E`→`G56R`, `MED12_P714F`→`P714L`), on the
grounds that `broadbox check` reports a B1 hard failure without it. Checked against our committed
`private/case_meta.json`, it **does not reproduce**: in the box we hold, `G56E` and `P714F` *are* held
out, the replacements are not, and the example matches all 122 ids with zero mismatches either way. The
commit notes the hold-out sample is drawn by `u34_build5.py` from the screen table and a fixed seed
alone — so if a rebuild yields a different sample than the committed artifact, **the builder and the
box have drifted apart.** That gap matters more than either id. Which side moved is not determinable
from our copy.

**B. A claim that needs its denominator stated.** A commit titled *"knowledge harness lifts the sandbox
agent from chance to +0.155 MCC"*. Per section 1, chance on this box's metric over 30 decided changes
spans −0.389 … +0.380, so **+0.155 sits inside the chance band.** The figure may well have been measured
on a different and larger set — in which case saying which set would settle it immediately.

---

## Still open

- **Model scores by family** — the organizers' bundle contains no scores; their README places them in
  this document. Once they are here we can chart best-per-family properly.
- **Judge calibration** — built and dry-verified (3 matched vague/specific pairs, 8 claims, every prompt
  builds); the scored run needs an API key in the environment.
- Whether task 2 scores correlation or error (section 2).
- Whether task 3 keeps its numeric class fields at all, given it has no ground truth (section 3).

## A harness finding worth passing to the BroadBox core team (2026-12-02)

**`check` can write its own measurement into a public file, and then fail the sandbox for it.**

When a flag is answered with a note, `check` records what it measured inside that note, in
`sandbox.json`. For test F2 - literal numbers in creator text that happen to equal a configured value -
that record is **25,327 characters** long, because it enumerates every number and every configuration
path the number equals. `sandbox.json` is a **public** file. Test E3, which looks for never-shown
values on the surface, then reads that record and reports a hard failure: *"8 numbers in a row are
those of the reference answer."*

It is reproducible in both directions. Removing only the recorded measurement, leaving the note's
words, clears the hard failure. Re-running `check` writes the measurement back and the hard failure
returns. An assistant cannot break the loop from inside `sandbox.json`, because any F2 note triggers
the write-back.

**In our case it is a false positive, and the reason is measurable.** The record holds 584 numeric
tokens but only **12 distinct values** - mostly JSON path indices and `minLength` values cycling - and
the token `4.0` appears exactly eight times, which is the "8 numbers in a row" E3 reports. Our own F2
note already explains that `4.0`: it is part of the licence name `CC BY 4.0`. Across 584 tokens drawn
from 12 values, a run of 8 will coincide with many things.

The decisive check is that the same record exists in our other sandbox, where E3 raises only a flag and
there are no hard failures. A record that genuinely contained hidden data would fail both; only the one
whose reference answer happens to share the cycle fails.

**Suggested fix, for whoever owns `check`:** store the measurement outside the sandbox's public files -
alongside the report under `.broadbox/` - or hash it, since its only job is to notice that the measured
value changed. Nothing about that job needs the values themselves to sit where the agent can read them.

## A second harness finding, now with decisive evidence: the write-back copies hidden data into the public file (2026-12-03)

Related to the write-back finding above, and the same class: `check`'s own bookkeeping makes a note
impossible to keep confirmed.

When a flag is answered with a note, `check` records what it measured inside that note. For test E3 -
never-shown values appearing where an agent can read them - the recorded measurement includes the
**location** of each occurrence, and for occurrences in `sandbox.json` that location is a **line
number**.

We confirmed E3's note on 2 December. It went back to `changed` with no edit to the flagged content at
all. Diffing the recorded snapshot against the current measurement:

    texts identical:  yes
    places: 23 in the snapshot, 23 now
      - sandbox.json, line 143
      + sandbox.json, line 1251

One entry differs, and the difference is a line number. Any edit that shifts lines in `sandbox.json` -
including edits to entirely unrelated fields, and including the note-keeping that `check` itself writes
back - invalidates the note.

The effect is that a note on E3 cannot stay confirmed across ordinary maintenance of the sandbox. We
twice attributed this to something else before measuring it: first to a non-deterministic check, then
to a transient `lab/` directory. Both were wrong. The measurement is perfectly stable between runs on
an unchanged file.

**Suggested fix:** record the location as something edit-stable - a JSON pointer such as
`variants[1].web_access.reason`, or a hash of the containing value - rather than a line number. The
purpose of the snapshot is to notice when the measured *value* changes, and a line number changes when
it has not.

### The decisive version of the above, found one tick later

The line-number problem is real but it is the smaller half. Here is the whole mechanism, from one
sandbox, with a JSON pointer rather than a line number as evidence.

E3 reports never-shown values appearing where an agent can read them. In our sandbox one such value is
the phrase `Extremely Skewed X-Chromosome Inactivation`, which legitimately lives in
`private/mechanism_priors.json`. We answered the flag with a note. `check` then recorded its
measurement inside that note, in `sandbox.json`.

Searching `sandbox.json` for that phrase now returns **two** occurrences, and both are inside E3's own
note:

    /check_notes[4]/measured/no_web, shared_text/texts[0]
    /check_notes[4]/measured/web, shared_text/texts[0]
    total: 2

There is no other occurrence. **The phrase is present in the public configuration file only because
`check` wrote its own measurement there.** The write-back copied a never-shown value out of `private/`
and into a file an agent can read.

The consequences compound:

1. The snapshot contains the flagged text, so it creates a fresh occurrence of exactly what E3 looks
   for.
2. The recorded location of that occurrence is a line number, and the occurrence sits inside the
   snapshot itself - so its line depends on where the note lands in the file.
3. The next run therefore measures a different location and the note reads `changed`.
4. Re-confirming rewrites the snapshot, which moves it again.

So an E3 note cannot be durably confirmed, and the reason is not author error. We tried twice and
attributed the failure to a non-deterministic check and then to a transient directory before measuring
it; both were wrong.

**How severe was it here? We checked, and the shipped bundle is clean.** `sandbox.json` is one of the
sixteen files in our public tarball, so anything in it reaches an agent. The bundled copy is 87,457
bytes and does **not** contain the phrase; our working copy, 105,299 bytes, does. Both carry all six
notes with their snapshots, and the difference is in what E3 measured:

    bundled snapshot:  4 texts - an assay description, and the readout names abundance, activity,
                       binding:BARD1
    current snapshot:  those four, plus "Extremely Skewed X-Chromosome Inactivation"

The four in the shipped bundle are readout names and an assay description, which our note argues are
legitimately shared with an agent that buys those readouts. The fifth is a mechanism-prior description
from `private/`, which is not. **So no never-shown value reached an agent in our case - but the
mechanism that would put one there is real, and it has already added one to our working copy.** We
report it because the next sandbox may bundle after the write-back rather than before.

**One further consequence for authors.** Our E3 note argues, in its own words, that the shared texts are
the names of the readouts an agent buys. That was true of the measurement when the note was written. The
measurement has since acquired a text that is *not* a readout name, so the note's argument no longer
covers its own measurement - and nothing warns the author of that, because the note still reads as
answered until the line numbers shift.

**Suggested fix, in order of value.** First, do not write measured *values* for a test whose subject is
the appearance of values - store a hash, or store the measurement outside the sandbox's public files,
as suggested for the earlier finding. Second, if a location must be recorded, use an edit-stable
pointer such as `variants[1].web_access.reason` rather than a line number. The first fix alone resolves
both findings.


## Finding 3: `mechanism_class_mix`'s justification contains one unsourced claim (found 2026-12-03)

`ffff-proto6`'s `mechanism_class_mix` result explains its first check - destabilisation must be used at
least as often as `lost_interface` - with two pieces of evidence. One is ours and traceable: buried
polar group **2.29x** and buried bulk >=60 cubic angstrom **2.15x** enrichment among fatal missense
against biological interface **1.15x**, over 2,181 fatal and 11,878 non-fatal rows, z = +8.20 and
+10.14. That is computed from this screen and reproducible from our own tables.

The other is not. The field says *"measured paired abundance and binding assays elsewhere give about
twelve destabilised variants for every one that loses a named partner."* **No study is named, no assay
is named, and no read method is recorded.** The sentence reads as a citation to anyone taking the box,
and an agent weighting its mechanism classes would reasonably treat it as one.

**Why it matters more than an ordinary missing citation:** this field does not report a result, it
*instructs*. It tells an agent which class distribution will score, and one of its two reasons cannot be
checked by the agent or by us.

**Two ways to fix it, and the choice is a decision about a submitted artifact rather than a bug fix:**

1. **Source it.** If the 12:1 ratio comes from a specific paired abundance-and-binding study, name it
   with its read method, as every other sourced claim in this project does.
2. **Withdraw it and restate the check as resting on the screen alone.** The screen evidence already
   supports the check on its own: 2.29 and 2.15 against 1.15 is a 2x gap with z above 8 on 14,059 rows.
   The check does not need the second leg to stand.

Option 2 costs nothing and makes the box honest immediately. Option 1 is better if the study exists.
What should not continue is a grading justification that half of which cannot be traced.


## Finding 4: stage 3 is one change short of being evaluable anywhere in the box (found 2026-12-03) — **RETRACTED 2026-12-03, see Finding 5**

The mechanism stage asks for a class per held-out change and scores the distribution with
`mechanism_class_mix`, which declares itself **"not comparable with fewer than four changes given a
class other than unexplained."** That floor is sound - a mix statistic on three items says nothing.

**But the box cannot produce four.** Measured end to end:

| | count |
|---|---|
| ERBB2 abundance measurements | 9,457 changes |
| ERBB2 activity measurements | 9,391 changes |
| ERBB2 changes in the viability screen | **223** |
| **ERBB2 changes with all three readouts** | **90** |
| **of those, depleting (lfc < -0.8547)** | **3** |

And every other gene has a complete chain for **zero** changes (census recorded earlier: ERBB2 90,
all others 0). So **three** is the maximum number of changes anywhere in this box for which a mechanism
class can be reached by measurement rather than assertion - against a comparability floor of **four**.

**The elimination method itself works.** On those three, using the chained set's own medians as the
within-library reference:

| change | lfc | abundance | activity | class by elimination |
|---|---|---|---|---|
| ERBB2 1022K | -1.0521 | 1.113 | 1.547 | **4** dominant_negative_or_toxic_gain |
| ERBB2 1089N | -1.2796 | 1.109 | 1.059 | **4** dominant_negative_or_toxic_gain |
| ERBB2 1233L | -0.9721 | 0.933 | 0.887 | **1** misfolding_or_destabilisation |

Two changes deplete cells while being **more abundant and more active than wild type**, which refutes
both loss-of-function routes and leaves the gain-of-function one. That answer would pass both of
`class_mix`'s checks (destabilisation 1 >= lost_interface 0; largest class 67% against a 70% limit) -
and `class_mix` would still withhold itself, because three is below four.

**What this means for the stage.** The method the stage rewards is demonstrable, the data to demonstrate
it exists for exactly three changes, and the metric that would score it requires four. The options are
the ones already on the table from the earlier stage-3 review, now with the arithmetic attached:

1. **Lower the comparability floor** - but a mix over three items is genuinely uninformative, so this
   trades a withheld number for a meaningless one.
2. **Keep the class fields and accept that `class_mix` will never report** on this box's data.
3. **Drop the numeric class fields and keep stage 3 as the reasoning exercise `mechanism_reasoning`
   already treats it as** - which was the earlier review's surviving option and which this measurement
   supports: the reasoning score needs no comparability floor and the three ERBB2 cases are excellent
   material for it.


## Finding 5: Finding 4 was wrong - the stage IS evaluable, and the answer fails the box's own class-mix check (found 2026-12-03)

**Finding 4 is retracted.** It claimed three classed changes is the maximum this box can produce,
against `mechanism_class_mix`'s comparability floor of four. That rested on defining a "complete chain"
as **viability + abundance + activity** - the one combination ERBB2 happens to have.

**A chain does not need abundance.** Activity and binding, measured together, separate a lost contact
from a broken enzyme without any abundance measurement at all. And BRCA1 has exactly that:

| gene | viability | abundance | activity | binding:BARD1 |
|---|---|---|---|---|
| BRCA1 | 142 | **0** | 3,848 | **4,327** |
| ERBB2 | 223 | 9,457 | 9,391 | 0 |
| HNRNPU | 93 | 755 | 0 | 0 |

**BRCA1: 18 changes carry viability, activity and binding. Six deplete. Three reach a listed class.**

**So the box's maximum classed answer is six, not three**, and `mechanism_class_mix` is comparable:

| change | route | class |
|---|---|---|
| ERBB2 1022K | abundance+activity: present, more active, still kills | 4 toxic gain |
| ERBB2 1089N | abundance+activity: present, more active, still kills | 4 toxic gain |
| ERBB2 1233L | abundance+activity: protein reduced | 1 destabilisation |
| BRCA1 51F | activity+binding: BARD1 binding lost, catalysis intact | 0 lost_interface |
| BRCA1 286K | activity+binding: BARD1 binding lost, catalysis intact | 0 lost_interface |
| BRCA1 67N | activity+binding: both intact, still kills | 4 toxic gain |

**AND THAT ANSWER SCORES 0.500.** Check two passes (largest class 50%, limit 70%). **Check one fails:
destabilisation 1 against lost_interface 2**, where the check requires destabilisation to be used at
least as often.

**This is the part worth the team's attention.** `class_mix`'s first check is justified by a prior drawn
from the **whole screen** - destabilisation features enriched 2.29x and 2.15x among fatal changes against
a real interface at 1.15x. But the changes where a class can be reached **by measurement** are not a
random sample of that screen: they are the changes that happen to carry two orthogonal assays, and those
are concentrated in a BARD1-binding library for BRCA1 and a kinase-activity library for ERBB2. **So the
best-evidenced answer the box can produce is penalised by a prior computed on a different population.**

Three options:

1. **Exempt measurement-backed classes from the mix check**, or weight the check by how each class was
   reached. A class reached by elimination from two orthogonal assays is not the same kind of claim as
   one asserted from a structural feature, and the check currently cannot tell them apart.
2. **Recompute the prior on the sub-population that can actually be classed** - the changes with two
   assays - and state it as such.
3. **Accept it**, and document that a fully-evidenced answer scores 0.5 here, so a reader does not
   mistake that for a weak answer.

What should not continue is a distribution check whose justification and whose test set come from
different populations, with the gap undocumented.


## Finding 6: the validation box's example submission omits the two fields the judged result reads (found 2026-12-03)

`mechanism_reasoning` declares `reads: ["mechanism.mechanisms", "mechanism.alternatives"]`. Those are
the only two fields the judge ever sees - the class numbers go to the three deterministic mechanism
results, not to the judge.

**`ffff-val`'s example submission contains neither.**

| box | `mechanism` block in `examples/submission.json` |
|---|---|
| `ffff-proto6` | `class_BRCA1`, `class_HNRNPU`, `class_MED12`, **`mechanisms`**, **`alternatives`** |
| `ffff-val` | `class_EEF2`, `class_NF1`, `class_FBXO42` |

So an agent that follows the validation box's own worked example produces an answer on which
`mechanism_reasoning` has nothing to grade. The three deterministic numbers would still compute; the
only part of the stage that judges reasoning would be unscoreable, and the agent would have no way to
know from the example that anything was missing.

**Neither existing guard catches it.** `sync.sh`'s drift guard compares the two boxes' purchasable
`evidence` enums and their `private/` tables - it does not look at `examples/submission.json`.
`harness/verify_example_submission.py` checks the example's keys against the private case lists, which
is a different question: it would notice a wrong gene or a missing change, not a missing top-level
field.

This is the second drift of the same shape. The first was `ffff-val` missing `silent_control` and
`mechanism_prior` from its purchase menu, which the drift guard was then written to catch. **The guard
was fitted to the drift we had found, so it does not see this one** - the same failure as a glob fitted
to the filenames that happened to exist.

**The fix is two lines in the drift guard**: compare the top-level keys of each box's
`examples/submission.json` mechanism block, and fail when the validation box is missing a field any
result declares it `reads`. That is a general test rather than one fitted to this instance, and it would
have caught the earlier menu drift too if the same pattern were applied to `evidence`.
