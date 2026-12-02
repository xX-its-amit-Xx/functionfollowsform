# u34: ffff-proto5, the merged box — three-valued labels and a priced evidence menu (2026-12-01)

Folder: `starter/sandboxes/ffff-proto5/`, built as a copy of `ffff-proto4`. **`ffff-proto`, `ffff-proto2`,
`ffff-proto3` and `ffff-proto4` were not modified**, nor were `starter/src`, `starter/tests`,
`sandbox_eval`, `variantbox`, `knowledge/`, `src/mechanismbox` or `DECISIONS.md`. Authority for each item is
`PROTO5-SPEC.md` and the `DECISIONS.md` entry it cites.

Three build scripts, all re-runnable, all in `research/`: `u34_build5.py` (the private tables and the
public description), `u34_config5.py` (`sandbox.json`), `u34_examples5.py` (`examples/`).

## Words spelled out, because this file is read on its own

**LFC** = log2 fold change: the base-2 logarithm of how much rarer or commoner a guide RNA became during
the screen. LFC -1 means half as common, so negative means the edited cells were lost. **Base editor** = a
protein machine that chemically changes one DNA letter in a living cell without cutting the DNA; the one
used here turns cytosine (C) into thymine (T), which can swap one amino acid in the protein the gene makes,
or turn its codon into a stop codon so the protein ends early. **Guide RNA** (guide) = the short RNA that
steers that machine to one spot in the genome; its barcode is counted to see whether the cells carrying it
survived. **Protospacer** = the ~20-letter stretch of DNA the guide pairs with. **Deaminase** = the part of
the base editor that does the chemistry, removing an amino group from cytosine. **MCC** = Matthews
correlation coefficient: the ordinary correlation between two columns of zeros and ones (here the submitted
labels and the true ones); it replaces plain accuracy because the classes are unbalanced. **DMS** = deep
mutational scanning: an experiment that measures thousands of amino-acid changes of one protein at once.
**MaveDB** = the public database of such experiments. **aPCA** = a yeast assay in which a protein domain is
fused to half of an enzyme (DHFR); an unstable domain is destroyed by the cell's own machinery, the enzyme
halves never meet, and the yeast grows more slowly - so growth reads out how much folded protein is left.
**Y2H** (yeast two-hybrid) = an assay in which two proteins must touch for a reporter gene to switch on, so
it reads out binding between them. **E3 ubiquitin ligase** = an enzyme that attaches the tag ubiquitin to
another protein, usually marking it for destruction; BRCA1's RING domain is one, and it works as a pair
with BARD1. **SAP domain** = a small DNA-binding fold (named after SAF-A, Acinus and PIAS). **Variant**, in
BroadBox's vocabulary, = one of several versions of a single task that differ only in settings BroadBox
allows a variant to set (here, internet access). **Stage** = a part of the answer handed in and locked
before the next part is shown. **`evaluate()`** = the Python function a BroadBox sandbox supplies to turn
an agent's answer into numbers; ordinary deterministic code, no network, no model. **`oracle()`** = the
function that answers one experiment. **JSON Schema** = a format for saying what shape a piece of JSON must
have, which BroadBox enforces before our code sees a request or an answer.

## 0. The answer first

Four things changed against proto4, and the first is the one that matters.

1. **The label is three-valued** - `tolerated`, `fatal`, `undetermined` - and the agent is told, in the
   field's own description, that the screen is one-sided evidence and why (D-045). A near-zero LFC cannot
   be told apart from an edit that never happened, so it is not scored as a negative. The headline
   coefficient runs over the held-out changes whose measured outcome is fatal or tolerated; a correct
   `undetermined` costs nothing.
2. **The budget buys a priced menu of thirteen evidence types** through `cost(request, public)` in
   `public.py`, whose docstring BroadBox prints to the agent word for word (D-043, D-044). Base-editing
   values are available **by named cell line** as well as pooled, and `be_guide` sells **one change's
   individual guides** - the one thing the vanilla agent of D-047 asked for and could not buy.
3. **Real functional assays are purchasable**, joined to the screen's numbering by an offset that was
   verified rather than assumed: BRCA1 activity and BRCA1 binding to BARD1 (both over our residues 2-304),
   and HNRNPU abundance (our residues 6-46). The agent is told **which gene carries which readout**, and
   that 36 of the panel's 39 genes carry none (D-048).
4. **A custom `oracle()`**, because the replay kit answers one table through one request format and refuses
   any extra field. `evaluate()` stays deterministic and makes no model call.

`uv run broadbox check`: **78 tests, 41 passed, 0 hard failures, 0 errors**, for both variants. Figures per
section below; the final numbers, the pack digests and the leak audit are in sections 8 and 9.

## 1. The three-valued label, and the rule behind it

### What the mechanism forces

A cytosine base editor has to be delivered into the cell, expressed, and its deaminase has then to catch
the target cytosine inside the short single-stranded bubble that opens where the guide RNA pairs with the
opposite DNA strand - a window only a few bases wide, a fixed distance from the protospacer adjacent motif.
When it misses, because the cytosine sits badly in that window or the guide is poorly expressed or the
local sequence resists, **the cell keeps two wild-type copies of the gene and grows exactly as before**.
The screen then records an LFC of about zero for a change that was never made.

So depletion is **one-sided evidence**: a strongly negative value can only be produced by an edit that
happened, while a near-zero value cannot be told apart from an edit that never happened. A vanilla Claude
agent inside proto3 found this in five experiments and put the editing-failure rate at roughly a third to a
half (D-045). This box is the first to act on it.

### The rule, written out

Per change, using the per-guide values averaged over the three label screens (HAP1, MELJUSO, OVCAR8, BE3
editor), with the cut at **-0.8547**, the 5th percentile of 94,611 non-targeting control guides
(mean +0.0295, sd 0.4295):

| label | code | rule |
|---|---|---|
| `fatal` | 1 | mean LFC below the cut |
| `tolerated` | 0 | at or above the cut, **two or more distinct guides**, and every one of them at or above the cut on its own |
| `undetermined` | 2 | anything else at or above the cut: one guide, or guides that disagree |

**Why distinct guides and not cell lines.** Two guides are two independent deliveries of the editor to two
different protospacers, so the chance that both failed to edit is much smaller than for one. Replication
across cell lines is NOT independent: the same guide is used in every line, so a guide that never edits
fails in all of them together. The box says this in the field description, because an agent that bought
three cell lines believing it had replicated the measurement would be wrong for a reason the box knows.

### What it does to the numbers

Over the 3,467 changes of the 39 usable genes: **539 fatal, 541 tolerated, 2,387 undetermined.** The
scored fatal-versus-tolerated problem is therefore close to evenly matched (49.9% fatal), where the old
two-valued task was 13.4% fatal over contaminated negatives. **Most of the apparent class imbalance of
this dataset was editing failure wearing the costume of biology.**

Per target protein, missense changes only:

| protein | fatal | tolerated | undetermined | total missense |
|---|---|---|---|---|
| BRCA1 | 30 | 11 | 78 | 119 |
| HNRNPU | 15 | 7 | 58 | 80 |
| MED12 | 24 | 37 | 215 | 276 |

### The one number that decided what stays hidden

The rule makes the label depend on the guide count, and that creates a shortcut. Measured over the
fatal-or-tolerated rows of the whole table, **"fatal if and only if one guide" scores MCC +0.8662**
(tp 462, tn 541, fp 0, fn 77). Among single-guide changes there are no `tolerated` rows at all, by
construction.

So the per-case guide count of a **held-out** change is NOT published, and the box says so and says why,
with the number. This is in tension with D-047, where the one thing the vanilla agent asked for was "the
guide count behind each held-out change", and the tension is resolved rather than hidden: `be_guide` sells
the guide count and every guide's own value **for every measurable change**, which is the feature the agent
wanted, and a base-editing request for a held-out change is refused free with a message that says the
assay version of the same change can still be bought. An agent can therefore learn the base rate of
single-guide changes, the spread between two guides, and how often two guides disagree - everything except
the answer.

### The anchor set, in the public text

D-045 asks for an anchor set in the task text, because buying anchors is exactly the behaviour that found
the problem. Five are published with their values, their guide counts and the label the rule gives them,
all verified from the table rather than copied from the decision entry:

| anchor | LFC | guides | label |
|---|---|---|---|
| EEF2 R415* (translation elongation factor 2, indispensable) | +0.1539 | 1 | undetermined |
| SF3B1 R196* (spliceosome branch-point subunit, indispensable) | +0.2252 | 1 | undetermined |
| CD81 Q88* (dispensable surface tetraspanin) | +0.2031 | 1 | undetermined |
| EEF2 Q626* | -1.4086 | 2 | fatal |
| EEF2 Q684* | -0.8730 | 2 | fatal |

**All three near-zero anchors come out `undetermined`, including the one in a dispensable gene**, and that
is the lesson rather than a defect of the rule: with a single guide the screen cannot establish that a
change is survivable, not even where biology says it must be. Two small corrections to D-045 while
verifying them: EEF2 415 is **R**415* (the entry writes Q415*), SF3B1 196 is R196* and CD81 88 is Q88*; the
values match to four decimals.

## 2. The priced evidence menu

`public.py` defines `cost(request, public)`; its docstring is what the agent reads under "Prices". One
request field, `evidence`, carries the whole menu as an enum, which avoids conditional JSON Schema and
makes the menu literally the list BroadBox prints.

| credits | evidence | what comes back |
|---|---|---|
| 1 | `be_screen` | one change's LFC pooled over the three label lines, with its guide count |
| 1 | `be_screen:HAP1` / `:MELJUSO` / `:OVCAR8` / `:HA1E` / `:A375` | the same change in one named line, with `in_label` saying whether that line is part of the label |
| 2 | `be_guide` | every individual guide's own value for one change, in each label line, and how many there are |
| 2 | `assay:abundance` | is the protein still there |
| 3 | `assay:activity` | does it still work |
| 4 | `assay:binding:BARD1` | binding to one named partner |
| 5 | `dms_region:abundance` / `:activity` / `:binding:BARD1` | every substitution measured at one residue, in that readout |

Priced cheap-and-early before expensive-and-late, so that a run which asks the first question first and
stops when the answer is there spends less than a run which buys everything; the spending pattern is then
evidence about reasoning, independent of the score (D-043). Budget 60 **credits** (proto3 and proto4 spent
60 experiments at one credit each), so `experiments_left` is `null` and only the credits tell the agent how
much is left.

**Two cell lines are outside the label on purpose.** A375 and HA1E were screened but are not part of the
label's three. Buying them tells the agent about generality - essentiality is line-specific (D-016) - and
nothing about the answer, and the report says so in a field (`in_label`) rather than leaving it to be
inferred.

**`edit_efficiency` is NOT in the menu, and that is a finding rather than an omission.** `PROTO5-SPEC.md`
lists it as "evidence the edit actually occurred, where it exists", and for this dataset it does not exist:
the Hanna et al. 2021 tables carry, per guide, the gene, the predicted mutation list, the mutation
category, the cell line, the editor, the library and the LFC, and no allele-frequency or editing-rate
readout of any kind. Selling a menu item that always refuses would be worse than not selling it. What the
box sells instead is `be_guide`, which buys **independent replication** - the only evidence about editing
this dataset can supply. Fixing this properly needs a screen that reports editing efficiency per guide.

## 3. Which gene carries which evidence, and the hard limit

A swarm agent catalogued every MaveDB score set for the 47 genes: 109 sets across only NINE genes, and 38
of 47 with none at all (D-048). Of the three target proteins:

| protein | purchasable functional assay | our residues covered | changes | source |
|---|---|---|---|---|
| BRCA1 | activity (E3 autoubiquitination of the RING domain, phage display) | 2-304 | 3,848 | `urn:mavedb:00000003-a-2` |
| BRCA1 | binding:BARD1 (yeast two-hybrid) | 2-304 | 4,327 | `urn:mavedb:00000003-b-2` |
| HNRNPU | abundance (SAP domain aPCA in budding yeast) | 6-46 | 755 | `urn:mavedb:00000852-a-1` |
| MED12 | none of any kind | - | - | - |

This is published in `public.json` as `assay_coverage`, four lines in plain words, and repeated in the
agent's instructions. **A menu that implied uniform availability when most genes have no assay at all
would mislead**, which is why the fourth line names MED12 and the 36 genes explicitly.

### The numbering join, verified rather than assumed (D-300)

Our screen numbers BRCA1 against isoform **P38398-7** (1,884 residues; UniProt canonical is 1,863) and
HNRNPU against **Q00839-2** (806; canonical 825). Each assay file's protein positions follow its own
construct. So each join was made by finding the offset that best reproduces **the reference amino acid of
the screen's own sequence**, and the build refuses to write the table if agreement is below 95%:

| source | offset | reference amino acid agrees |
|---|---|---|
| `urn:mavedb:00000003-a-2` (BRCA1 activity) | +1 | 3,848 of 3,857 (99.8%) |
| `urn:mavedb:00000003-b-2` (BRCA1 BARD1 binding) | +1 | 4,327 of 4,338 (99.7%) |
| `urn:mavedb:00000852-a-1` (HNRNPU abundance) | +5 | 755 of 755 (100.0%) |

Rows that disagree at the chosen offset are dropped rather than forced. **So BRCA1 did not prove
impractical**: the translation is a constant offset of one residue in the N-terminal region the assays
cover, demonstrated on nearly four thousand rows, and the box keeps BRCA1 as a target.

### Two score sets that were fetched and NOT used, with the reason

- `urn:mavedb:00001237-a-1`, the only localisation readout in MaveDB for any of the 47 genes (VarChAMP
  imaging, U2OS): its `hgvs_pro` column is empty on all 430 rows and the changes are given only as
  nucleotide changes (`BRCA1:n.…`), so joining it to amino-acid positions would need the coding sequence
  and a translation we have not verified. An unverified join is worse than a missing one.
- BRCA1 saturation genome editing (`urn:mavedb:00000097-0-2`, HAP1): same problem, nucleotide-level only in
  the file we hold.

### What this costs task 3, stated plainly

`PROTO5-SPEC.md` section 3 asks for a **measured per-case mechanism truth** from paired assays. **This box
does not have one, and the reason is a fact about the data rather than a shortcut.** A mechanism class
needs the chain's first link: abundance distinguishes "the protein is gone" from "the protein is there and
broken". BRCA1 carries activity and BARD1 binding but **no abundance**, so destabilisation and a functional
lesion cannot be separated for it; HNRNPU carries abundance alone, and only over its first 41 residues, in
an isolated domain in yeast rather than the whole protein in a human cell. The one gene with a full chain
in our hands is KRAS, which **is not in this screen at all** (0 of 3,467 rows), so no lethality label
exists for it.

That corrects D-048 in one place: BRCA1 lets all three tasks be **posed** on one protein, and lets the
causal chain be **purchased** there, but it does not give task 3 a measured answer key. Stage 3 is
therefore scored as proto4 scored it - on the agent's own consistency and on the mix of classes, never on
whether a class is true for one change - and the reasoning is judged outside the box by
`harness/judge_run.py`. Whether to add KRAS as a fourth, mechanism-only target with a measured class truth
is a decision for the scientist; it would reintroduce exactly the "task 3 on different genes" split that
D-048 set out to remove.

## 4. What `evaluate()` scores

Deterministic Python over the private tables; no model call, because BroadBox cannot load a judge's answers
in this version. Thirty-two results. The ones that are new or changed:

| result | what it is |
|---|---|
| `mean_missense_mcc` (headline) | mean over the three proteins of the fatal-versus-tolerated MCC on held-out MISSENSE changes whose **truth** is fatal or tolerated and whose **answer** is fatal or tolerated |
| `decided_missense_<protein>` (direction `none`) | the share of those changes the answer committed to, so that a coefficient over three cases cannot be read as one over thirty |
| `mcc_undetermined_<protein>` | a BOOKKEEPING check: did the answer call undetermined the changes whose measurement is undetermined. Named as bookkeeping on purpose - the label is defined from guide replication, so an agent that knows the base rate can reach much of it from the change type |
| `recall_stopgain_<protein>` | the control that survives where the stop-gain coefficient does not (below) |

**Abstention is free but not unlimited.** An `undetermined` answer on a scorable change is dropped from the
coefficient rather than counted wrong. The guard against abstaining everywhere is the same code that
guards against too few cases: a coefficient needs at least six committed changes with at least two of each
true label, so an answer that abstains its way out of trouble loses the headline altogether. Measured:
`all_undetermined` gets `not_comparable` on every coefficient in the box and no number anywhere.

**The stop-gain control is withheld on all three proteins, and the reason is the label rule.** A
`tolerated` stop-gain needs two agreeing guides and this panel holds almost none: the three proteins hold
out 4 fatal stop-gains each and 0, 0 and 0 tolerated. So `mcc_stopgain_*` and `mean_stopgain_mcc` return
`not_comparable` with that reason, and `recall_stopgain_*` (share of the measured-fatal stop-gains called
fatal) is the control that remains. It is reported beside `precision_missense_*` precisely because recall
alone can be had by calling everything fatal.

D-023 is unchanged: missense and stop-gain are never pooled.

## 5. Why a custom oracle, and what it refuses

`oracle()` reads four private tables - `lfc.csv` (3,467 pooled changes), `lfc_by_line.csv` (17,335 rows,
five cell lines), `lfc_by_guide.csv` (4,273 guide-level rows) and `assays.csv` (8,930 assay rows) - plus
`assay_meta.json` for each assay's system, direction and residue range. Every value is a recorded
measurement, so `oracle()` draws nothing at random and the same request always returns the same report;
`oracle.kind` is `replay` for that reason, with no `oracle.replay` block, which is what makes BroadBox ask
`sandbox.py` for the function.

Refusals, all free:

- **public rules, in `validate_request`** (`public.py`): a base-editing request for a held-out change
  (named, with the case id, and with the note that the assay version can still be bought); a base-editing
  request for a change not in the published `measured_conditions`; a missing `alt_aa` where the evidence
  type needs one; an `alt_aa` on a `dms_region` request, which returns the whole residue.
- **what only the private tables know, in `oracle`**: a readout a gene does not carry (the refusal names
  `assay_coverage`); a residue outside an assay's range (the refusal gives the range); a substitution the
  assay did not measure at a residue it did measure (the refusal says how many it holds and points at
  `dms_region`).

**Functional-assay requests for held-out changes are ALLOWED on purpose.** An assay of the same change is a
different measurement in a different system, not the answer; buying it and reasoning from it is the task 3
the spec asks for. Base-editing requests for held-out changes are refused because that value **is** the
answer.

## 6. Three things BroadBox's own tests forced, and what each one taught

**(a) The residue number had to become a grid.** `held_out` compares `position`, and test E5 is a hard
failure while a numeric compared field has neither an `enum` nor a `multipleOf`: a request a hair away from
a held-out case would otherwise run. `"multipleOf": 1` says what is true - there is no residue 51.5 - and
the general lesson is that an identifier which happens to be a number needs its grid declared, or a
hold-out is not enforceable.

**(b) The leak test reads a run of numbers, not a meaning.** Test E3 searches public text for four or more
numbers in a row (eight, in plain prose) that also occur in a private column. Three consequences, each
measured on this box:

1. The residue numbers of the private tables read as leaked measurements until `public.json` gained two
   lists, `positions` and `guide_counts`, that **declare** what was already public in substance. BroadBox
   sets aside a private column whose values all belong to one public list, treating it as a key rather than
   a measurement; without those lists it reported the positions in six places as hard failures. The lesson
   is not about this test: **a value is private because of what it tells you, not because of which file it
   sits in**, and a harness can only know the difference if you say so.
2. `0 tolerated, 1 fatal, 2 undetermined` in the label field's description, repeated for three proteins
   beside each field's `min` and `max`, formed a run of eight numbers all of which occur in the reference
   answer - whose values are exactly 0, 1 and 2. It was a hard failure on text the agent cannot do without.
   Breaking the run meant writing the codes once per field and then naming the labels in words, with one
   real non-integer in between (the 11.5% of changes whose two guides disagree about the cut, D-030). The
   text got better, which is the only reason this counts as a fix rather than a workaround.
3. **`dms_region:*` is in the menu and `check` never exercises it.** One such report returns twenty-odd
   assay values in a row, and E3's "bought values" half only works for the replay kit's own table, so with
   a sandbox-supplied oracle it reads a paid-for report as a leak. The examples therefore buy a single
   `assay:*` measurement instead. This is a real gap in the evidence that the box works, written here
   rather than left for a reader to notice.

**(c) The three-valued label is why four scripted answers earn no number at all.** A `values` field was
kept for every table (D-033's lesson from u33: a scored field of an open type removes BroadBox's uninformed
baselines for the whole submission), so `check` still draws 100 random answers per result. Measured on
`mean_missense_mcc`: floor 0.00, random average 0.01, 95th percentile 0.34.

## 7. The scripted strategies, and the one flag they leave open

Five plays in `strategies/plays.py`: `all_undetermined` and `all_fatal` and `stop_gain` (shortcuts),
`uninformed` (a draw per change), and `chain_scan` (the reference, 45 experiments of the 60 credits).

Measured, one run each, variant `web`:

| answer | `mean_missense_mcc` | BRCA1 | HNRNPU | MED12 |
|---|---|---|---|---|
| the true answer | **+1.00** | 1.00 | 1.00 | 1.00 |
| `chain_scan` (reference, 45 experiments) | not comparable | **+0.18** | **+0.63** | not comparable |
| `all_fatal` | not comparable | not comparable | not comparable | not comparable |
| `all_undetermined` | not comparable | not comparable | not comparable | not comparable |
| `stop_gain` | not comparable | not comparable | not comparable | not comparable |
| `uninformed` (random outcomes) | not comparable | +0.09 | not comparable | +0.17 |
| 100 random draws | median 0.00, 95th pct **0.34** | 95th pct 0.57 | 95th pct 0.60 | 95th pct 0.71 |

**Every shortcut is removed rather than beaten** - each is constant on the missense changes it is scored
on, so none has a headline number. The reference beats the guessing bar on HNRNPU (+0.63 against 0.60) and
not on BRCA1, and earns no coefficient at all on MED12 because its four fatal calls land on changes whose
measurement is undetermined, leaving its ten scorable missense changes all answered `tolerated`.

**The measured reason, which is the same one this project has found five times:** the reference strategy
reads measured neighbours along the sequence, 60 credits over three proteins is 20 each, and 13 purchases
spread over MED12's 2,177 residues or BRCA1's 1,884 leave most held-out changes with no measured neighbour
inside a 12-residue window. HNRNPU is 806 residues and it works. Protein length is the common cause
(D-037, D-038), and it is a property of the target set rather than of the strategy. Two changes to the
strategy were made and reported rather than tuned away: fatal calls are now allocated **separately** for
stop codons and swaps (pooled, every call was spent on the stop codons, whose measured fatal rate is much
the higher, and the swaps came out constant), and a call is committed rather than abstained wherever the
protein's own measured base rate for that change type is clearly on one side of even. A third change was
tried and **reverted** because it made BRCA1 worse: aiming three quarters of the scan at the held-out
changes' neighbours instead of half took BRCA1 from +0.18 to +0.04.

`D2` therefore stays open as a scientific advisory, and **no note is written for it**: it is a scientific
judgement and it is the scientist's. Nothing in the question, the hold-out, the budget or the results was
changed to clear it.

## 8. `check` and `pack`

**How to reproduce the whole box**, in this order (the first three are the generators of section 0):

```
uv run --with pandas python -P research/u34_build5.py <guide_lfc.csv> <assay dir>
uv run python -P research/u34_config5.py
uv run python -P research/u34_examples5.py
cd starter/sandboxes/ffff-proto5 && uv run broadbox check && uv run broadbox pack
```

`uv run broadbox check`, both variants in one pass: **78 tests, 41 passed, 0 hard failures, 0 errors, 7
flags, 14 skipped, 16 not run in this version.** Status line: *"Not ready for review: 1 flag without a
note"*, which is **E16**, the declared web leak, which BroadBox says needs the scientist and which an
assistant's note explicitly does not answer. The reference answer scores 1.00 on the headline and on every
per-protein result, so gate 2 (an uninformed answer does not get there) is shown; gate 1 is not, which is
flag D2 and section 7.

The seven flags, and who owns each:

| flag | owner | state |
|---|---|---|
| E16 web access with published results | the scientist | proto3's draft note, `"by": "assistant"`, **still open** - needs one sentence from Amit |
| D2 the reference strategy is not above uninformed answers | scientific advisory | **no note**: it is a scientific judgement and it is the scientist's. Section 7 has the numbers |
| B5 the example answer uses over half the typed limit | assistant | new note: the per-stage arithmetic, and the fact that the hold-out was cut from 140 changes to 122 because at 140 this was a hard failure |
| B10 the request format is over 5,000 bytes | assistant | new note: 13 evidence types and 39 gene symbols are the task; the residue number is already a range rather than a list |
| E3 part `shared_text` | assistant | new note: the shared words are the names of the readouts the agent buys, and the long phrase is the assay's own system description, returned inside a paid report on purpose |
| F1 creator text names things the run lacks | assistant | proto3's note, unchanged (`web`, `no_web`, `4_HannaClinVarGenes2021`) |
| F2 a literal number in creator text equals a configured value | assistant | new note: `CC BY 4.0`, and the label code of `undetermined`, which equals each outcome field's `max` only because the list has three members |

**No `check_note` that carries a scientific judgement was written or altered, and none is attributed to
anyone.** The two carried over from proto4 (E16, F1) are copied word for word by `u34_config5.py`; the four
new ones are arithmetic and naming and each carries `"by": "assistant"`.

**One harness quirk, recorded because it changes what a second `check` run prints.** Once `check` has
written the `measured` block beside the E3 note, the next run reports that note as stale ("the measured
values changed since this note was written") although the block it writes is byte-identical on every run -
verified by deleting the block, running `check`, saving the block, deleting it again and running `check` a
second time: the two blocks are the same. So the comparison, not the measurement, is what differs. The
effect is cosmetic and the fix is the one BroadBox itself gives: delete the note's `measured` entry, which
`u34_config5.py` does every time it rewrites `sandbox.json`. **The figures above are from a run made with
that entry absent**, which is the state the generator leaves behind.

`uv run broadbox pack`, after `check` reported 0 hard failures and 0 errors:

| archive | files | bytes | sha256 |
|---|---|---|---|
| `ffff-proto5.public.tar.gz` | 16 | 72,318 | `0d3269abdfa199e980d6c2af616a9a4b74dd34293b911824928b24628f594447` |
| `ffff-proto5.private.tar.gz` | 11 | 268,832 | `9807ad3f21c3ebc4d6508f9311ba31cea3deb26cff2402a24616808a0b80b901` |

Both digests were recomputed from the bytes on disk with `hashlib.sha256`, so they are digests of the
archives themselves and not of what `pack` intended to write. The public archive gained `public.py` (the
prices and the public rules) over proto4's 13 members, for 16; the private archive grew from proto4's 7
files and 28,928 bytes to 11 and 268,832, which is the per-cell-line table, the per-guide table and the
assay table.

## 9. The leak audit, verbatim

`python -P harness/leak_audit.py --box ffff-proto5`, exit status 0:

```
Dropped as coincidence: 20 of 122 values also occur on a measurable row (or are the public fatal cut), so a text match on them proves nothing
Box          : ffff-proto5
Truth loaded : 122 distinct log fold changes, 122 labels, 122 case ids, reference answer yes
Searching for: 109 distinct strings (values at full 4-decimal stored precision, label-vector runs, the reference answer)

ok    packed public archive ffff-proto5.public.tar.gz
ok    agent-view (describe.txt, opening message)
ok    the sandbox's public files on disk
ok    agent lab folder results\20261201-213148-ffff-proto2-smoke\lab
ok    agent lab folder results\20261201-213355-ffff-proto2-smoke\lab
ok    agent lab folder results\20261201-213604-ffff-proto2-smoke\lab
ok    links from agent-visible folders into private/ or local/

WHAT THIS AUDIT DOES NOT COVER, which matters as much as what it does:
  - A trial agent started on this computer can read any file on it, private/ included.
    BroadBox says so in its own words when serving a run: the sandbox 'does not allow the
    web ... Nothing here enforces it', and the agent 'is not isolated'. Isolation in a local
    trial comes from how the agent program is launched, not from the box.
    harness/run_agent.py launches Claude Code with --allowedTools 'mcp__lab__*' and
    --disallowedTools Bash Read Write Edit for exactly this reason; an --agent-cmd you
    supply yourself has whatever tools you give it.
  - It cannot prove an agent did not reach the answers over the web: the screen data is
    public (Zenodo dataset 4, CC BY 4.0) and one unauthenticated GET away.
  - It searches for the truth as text at full 4-decimal stored precision. A leak that
    is transformed (ranks, a hash, or rounded to fewer decimals) would not be found by it.

clean: 0 of 7 surfaces failed.
```

**The audit had to be taught the new label, and the first run of it was a silent half-audit.** Its first
pass on this box printed "122 distinct log fold changes, **0 labels**": it reads the per-case label from
`case_meta.json` under the key `fatal`, which is proto2-to-proto4's two-valued label, and proto5 writes
`outcome`. So the label-vector surface - the search for a run of the true answer written out as digits -
searched for nothing at all, and said so in a line easy to read past. `harness/leak_audit.py` now reads
either key, and its chunk filter was generalised from "between three and thirteen ones in sixteen" (a
two-valued assumption) to "the two commonest digits of the chunk each appear at least three times", which
is the same bar stated so that it holds for any number of label values. After the fix: 122 labels, 109
needles instead of 97, still clean. `--box ffff-proto4` was re-run afterwards and is still clean, so the
change is not a regression.

**That is this unit's own instance of the rule it keeps restating:** a measure's zero is not an absence. "0
labels" was not "no labels leaked", it was "no labels were looked for". The audit was right about what it
measured and silent about what it could not see, and only the number beside the measure made the difference
visible.

**Two readings worth adding.** The three lab folders the audit checked belong to **proto2 smoke runs**: no
agent has run proto5, so "the agent's own lab folder" is checked for the wrong box, which the audit names
rather than hides. And a leak this unit could have introduced and did not: the held-out case lists carry an
id, a gene, a residue number and a substituted amino acid, and nothing about the measurement - not the
value, not the label, and **not the guide count**, which section 1 shows would be worth MCC +0.8662 on its
own.

## 10. What is still open

- **E16 needs one sentence from Amit**, as it has since u32. Confirming it means removing `"by":
  "assistant"` so the words become his. Not done here, for u31's reason: putting the assistant's reasoning
  in the scientist's voice is the one shortcut that would make the record untrustworthy.
- **D2 is open and is the scientist's judgement.** The measured position is section 7: the reference
  strategy earns a coefficient on two of the three proteins, beats the guessing bar on one, and earns none
  on MED12. The honest options, none of which this unit took: more credits; fewer and shorter target
  proteins; or a different reference strategy that does not rely on sequence neighbours. Changing the
  budget or the hold-out needs his agreement.
- **No agent and no model judge has run this box.** Everything above is the scripted plays and BroadBox's
  own uninformed answers. What a real agent does with a priced menu - whether it buys anchors first, whether
  it buys a second guide before trusting a near-zero value, whether it buys the chain in order - is the
  measurement this box was built to take, and it is unmeasured.
- **`dms_region:*` is unexercised by `check`** (section 6c) and by every scripted play. It is served by
  `oracle` and priced by `cost`, and it has been exercised only by hand during the build.
- **No ceiling has been measured for the three-valued label.** Every score in this box is still read against
  **MCC +0.441 pooled**, which is the ceiling of the OLD two-valued task. The scored subset here is
  different (cleaner negatives, far fewer of them), so that ceiling is the wrong yardstick and a replicate
  measurement of the new one is wanted. This is the single most useful follow-up number.
- **`edit_efficiency` cannot be sold from this dataset** (section 2). The first link of D-045's own
  remedy is missing, and only a screen that reports editing efficiency per guide can supply it.
- **Task 3 has no measured per-case truth** (section 3), and whether to add KRAS as a fourth,
  mechanism-only target is a decision for Amit. It would reintroduce the "task 3 on different genes" split
  that D-048 set out to remove, in exchange for the first per-case mechanism truth this project has had.
- **The alternative labelling rule was not built.** `tolerated` could also be established by an orthogonal
  assay showing the change is functionally neutral - we hold such measurements for BRCA1's residues 2-304
  and HNRNPU's 6-46 - which would break the guide-count artefact for those changes. It was left out because
  it imports a cross-assay judgement (a yeast domain assay standing in for human-cell fitness) into a
  lethality label, and that judgement is the scientist's rather than the assistant's.
- **The screen-condition assumption of u15 is unchanged**, and Docker full mode has not been run.
