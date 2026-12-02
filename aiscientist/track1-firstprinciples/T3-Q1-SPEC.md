# T3-Q1-SPEC: the scorability mask, for a worker to implement

Track 3, Queen 1, 2026-12-02. Written so that someone who did not do the research can write the code.
Read `aiscientist/track3-network/SCORABILITY.md` for what the verdicts mean and
`T3-Q1-PROVENANCE.md` for where each column came from. **Do not re-derive the curation.** The data is
already on disk; this spec is about the skill and the adapter.

**Scope, stated first so nothing is overclaimed.** This skill makes no prediction about biology. It
answers one question — *is this row a row the instrument isolated?* — and the only score it can move is
moved by taking the fatal budget off rows nothing isolated. That is a **measurement correction**, and
every output of this skill must say so in words, not only in a comment.

---

## What ships

Two halves were specified. **One ships, one is dead.**

| half | status | why |
|---|---|---|
| **Attributability** (bystanders + silent-guide null) | **SHIPS** | stands on `n_edits` and `mutation_list`, needs no motif and no guide sequence |
| **Editing propensity** (the 5' motif) | **DEAD — kill criterion fired** | the screen's annotation contains zero 5'-GC rows against a 26.31% opportunity (log10 P = -484.7). Not a weak effect: an absent contrast. The prespecified positive control is UNRUNNABLE with a zero denominator |

So the worker implements **the attributability half alone**, and the skill's own notes must say which
half shipped and that the other was killed by an absent contrast rather than by a null result.

---

## Inputs

| path | what it is | required |
|---|---|---|
| `aiscientist/track3-network/data/scorability.csv` | 21,000 rows, 30 columns, the curated table. Schema in `T3-Q1-PROVENANCE.md` | **yes** |
| `aiscientist/track1-firstprinciples/data/T3-Q1-silent-null.json` | the silent-guide null per gene per cell line, plus the six fatal-cut values | yes |
| `aiscientist/track1-firstprinciples/data/T3-Q1-prespecified-tests.json` | per-gene leakage results, to be reproduced not recomputed from scratch | for the regression test |

Nothing else. In particular: **do not read `starter/sandboxes/ffff-proto5/private/`**, and do not fetch
anything at run time — the skill must work offline inside the box.

---

## Outputs

### 1. The skill: `aiscientist/skills/scorability.py`

A single function, plus a command-line entry point.

```python
def scorability(gene: str, position: int, ref_aa: str, alt_aa: str,
                cell_line: str | None = None) -> dict:
    """Return the instrument's verdict on one amino-acid change.

    Keys, every one of them required in the return value:
      verdict        "measured" | "unattributable" | "unknown_row"
      confidence     "high" if the row is in the table, else "none"
      n_guides                int   | None
      n_guides_isolating      int   | None
      n_edits_max, n_edits_min int   | None
      bystander_aa_changes    list[str]
      bystander_nonaa_edits   list[str]
      silent_null_mean, silent_null_sd, silent_null_frac_below_cut, silent_null_n
      fatal_cut               float | None
      means                   str   one sentence: what the verdict asserts
      does_not_mean           str   one sentence: what it does NOT assert
      source                  "computed from the Hanna 2021 library's predicted-edit annotation
                               (Zenodo BE3D deposit 4_HannaClinVarGenes2021); attributability only,
                               not occurrence"
    """
```

**The lookup rule.** Key on `(gene, position, ref_aa, alt_aa, cell_line)`. If `cell_line` is `None`,
return the consensus over the cell lines present: `unattributable` if **any** cell line's row is
`unattributable` (the bystander structure is a property of the library, so it should be identical across
lines — assert that it is, and if it is not, return `unattributable` and set
`evidence_note = "inconsistent across cell lines"`). If the key is absent entirely, return
`verdict = "unknown_row"` and `confidence = "none"`. **Never return `measured` for a row that is not in
the table.** Absence of a row means the library has no guide annotated for that change, which is a
different and stronger statement than "we measured it and could attribute it".

**`means` / `does_not_mean` are not decoration.** They are the reason this skill is honest, and the
harness judge reads them. Copy them verbatim from `SCORABILITY.md`'s verdict sections. In particular,
`does_not_mean` for `measured` must contain the words *"does not mean the edit happened"*.

### 2. The adapter: `aiscientist/skills/adapters/scorability_adapter.py`

Exposes `scorability` as a tool the sandbox's agent can call. The tool description must state, in the
agent-facing text:

- what the verdict is computed from (bystander structure of the predicted-edit annotation),
- that it says nothing about whether the edit occurred,
- that the fatal rate differs between the two verdicts (19.29% against 11.54%), so the agent must not
  read `unattributable` as "probably tolerated".

### 3. The budget re-report: `aiscientist/track3-network/data/budget_shift.json`

The whole point. For each gene, with the mask applied and with it not applied:
`n_scorable`, `n_fatal`, `fatal_base_rate`, and the fixed fatal budget. Plus, at the top, the
single sentence a reader needs: how much of the score change is attributable to the reduced set rather
than to any prediction.

---

## The rule, exactly

```
A guide ISOLATES a change iff
      it is annotated to make exactly ONE amino-acid change (that change), AND
      its mutation_list contains NO non-amino-acid token.

A non-amino-acid token is any ";"-separated token that does not match
      <single letter><integer><single letter>
In this dataset they are exactly:  "UTR"  and  "EXON<n>:<+|-><k>"  (e.g. "EXON23:-3").
There are 48 such token occurrences across 7 distinct guides. DO NOT discard them and DO NOT
let a naive "first letter != last letter" test treat "UTR" as a U-to-R substitution: that mistake
manufactures 12 phantom anomalies.

verdict(gene, position, ref_aa, alt_aa, cell_line) =
      "measured"        if at least one guide for that change in that cell line isolates it
      "unattributable"  otherwise
```

`n_guides` is **not** an input, by design. That is the whole content of D-051's "clean fix": an
exclusion defined by something independent of measurement depth.

---

## The regression test the worker must write and keep green

These are the numbers this queen measured. A build that does not reproduce them has changed the rule.
All on `scorability.csv` as delivered.

| quantity | expected |
|---|---|
| rows | 21,000 |
| genes / cell lines | 47 / 5 |
| missense rows / stop-gain rows | 19,084 / 1,916 |
| `verdict == measured` | 15,366 |
| `verdict == unattributable` | 5,634 |
| `verdict == unmeasured` | **0** |
| rows with a non-empty `bystander_nonaa_edits` | 25 |
| `motif_class == disfavoured` | **0** |
| Spearman(mask, `n_guides`), missense, 44 non-proto5 genes | **-0.0943** |
| Spearman(mask, `n_edits_max`), same set | **+0.6145** |
| Spearman(`propensity_computed`, `n_guides`), same set | **-0.0094** |
| mean per-gene MCC of the mask alone, same set | **+0.1091** (41 genes defined, 3 undefined) |
| mean per-gene MCC of "fatal iff one guide" (the D-051 comparator) | **+0.7839** (42 genes) |
| fatal rate, `measured` / `unattributable`, same set | **0.1154 / 0.1929**, ratio **1.672** |
| scorable missense rows, 44 genes, and share unattributable | **7,101**, of which **1,893 = 26.7%** |
| gene x cell-line pairs with a zero silent null | **43 of 230** |

The three proto5 target genes, reported and used for nothing: BRCA1 27.2% of 320 scorable rows,
HNRNPU 33.2% of 208, MED12 25.7% of 645.

---

## Failure modes, in the order they are likely

**F1 — Dropping `unattributable` rows and keeping the old fatal budget.** This raises MCC for free and
is the single most likely way to turn an honest correction into a quiet cheat. The fatal base rate is
**1.672 times higher** among the rows being dropped (19.29% against 11.54%), because a guide that
changes two amino acids has two chances to break the protein. **Mitigation:** `budget_shift.json` is a
required output, not optional, and the skill's report must print the base rate before and after on the
same line. The fixed-budget threshold must be recomputed on the reduced set.

**F2 — Treating `unattributable` as "probably tolerated".** It is the opposite: those rows are
fatal-enriched. **Mitigation:** the adapter's tool description says so, and `does_not_mean` says so.

**F3 — Reading the mask's MCC of +0.1091 as leakage and rebuilding.** It is not leakage; it is the
bystander effect in F1. The discriminating evidence: rho with `n_guides` is **-0.0943** (near zero,
wrong sign) while rho with `n_edits_max` is **+0.6145**, and the guide-count rule scores **+0.7839** on
the same rows. **Mitigation:** the worker records all four numbers next to the +0.1091 and does not
rebuild.

**F4 — Using `propensity_computed` or `motif_class` as a model feature.** Forbidden, for two reasons
in `T3-Q1-MOTIF-SIDECAR.md`: the discriminating level (5'-GC) has zero members, and the remaining
contrast (TC/CC against AC) is one Komor 2016 explicitly calls null. Anything that gains from it is
fitting codon composition. **Mitigation:** the skill must not accept those columns as features; raise
on an attempt.

**F5 — Dividing by a zero silent null.** 43 of 230 gene x cell-line pairs have
`silent_null_frac_below_cut == 0.0`, with denominators in the tens. **Mitigation:** use a difference
with an interval, not a ratio; return `None` for the ratio and set a flag. Never substitute a
panel-wide mean — that is the precise error rule (c) exists to prevent, and it is how nine conclusions
in this project were retracted.

**F6 — Reporting the stop-gain motif contrast as a finding.** The favourable group's fatal fraction
(0.3413, 341/999) is *lower* than the neutral group's (0.4063, 154/379), intervals barely overlapping.
That is the opposite of the motif hypothesis and almost certainly a confound: gene, cell line, guide
count and above all **amino-acid identity** all differ between those groups, because which 5' base is
possible constrains which reference codon can be there. **Mitigation:** if it is reported at all, the
confound list goes in the same sentence.

**F7 — Letting the mask leak into `unknown_row`.** If a change is not in the table, the library has no
guide for it; that is not `measured` and it is not `unattributable`. Returning `measured` there would
silently assert a measurement that does not exist.

**F8 — Using `label_public_rule` on A375 without splitting by editor.** A375 is the only cell line with
a BE4max screen, so its 4,188 both-editor rows pool BE3.9max and BE4max guides in `mean_lfc` and use
BE3's cut (-0.8824) rather than BE4's (-0.9317). **Mitigation:** `label_public_rule` is for reproducing
the leakage numbers and nothing else; split A375 by editor before any other use. The verdict columns
are unaffected — they never touch the LFC or the cut.

**F9 — Forgetting that the file is silent on 3,331 measured guide rows.** The intron (2,196), splice
site (888) and untranslated-region (247) guides have no amino-acid change, so they are not in
`scorability.csv`. A splice-site guide is among the most informative rows in the screen. If a
downstream analysis needs them, it needs a second file, and this one's absence must not be read as
their absence.

---

## What the worker must NOT do

- Must not read `starter/sandboxes/ffff-proto5/private/`, or tune anything on BRCA1, HNRNPU or MED12.
  Those three genes' rows are in the table because the Zenodo source is public; their test numbers are
  reported separately in `data/T3-Q1-prespecified-tests.json` and were used for no decision here.
- Must not claim the skill says an edit occurred. It does not and cannot (D-045 stands).
- Must not fetch at run time. Everything needed is on disk.
- Must not report that a check passed without saying what it does not cover. Every check in this spec
  has that sentence already written; copy it.
