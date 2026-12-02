# T3-Q2 SPEC — `cell_line_switch`: the per-line route veto

For a worker who did no part of this research. Everything needed to write the code is here. Written
2026-12-02 by the Queen of Track 3 Q2. Read `T3-Q2-PROVENANCE.md` for why the rules are what they are;
you do **not** need it to implement this.

## What you are building

Two things.

1. **A rebuild script** that regenerates `aiscientist/track3-network/data/cell_line_switch.csv` from
   source, so the table is reproducible rather than a one-off artefact.
2. **A skill**, `aiscientist/skills/cell_line_switch.py`, plus a harness adapter, that answers one
   question for the box's agent: *given a cell line and a proposed route to death, can that route
   physically run in that line?* It returns `permitted`, `vetoed` or `unknown`, with the reason, the
   source, and the read method.

The skill is a **veto**, not a predictor. It must never return a lethality score, and it must never
return a per-line ranking of apoptotic priming from our own screen. Section 6 says why.

---

## 1. Inputs

| path | what it is | notes |
|---|---|---|
| `C:\Temp\ffff\curated\guide_lfc.csv` | 230,156 guide-level rows. Columns: `gene, guide_id, screen, editor, library, cell_line, category, mutation_list, first_edit_pos, first_edit_ref, first_edit_alt, n_edits, LFC` | the only screen input |
| `aiscientist/track1-firstprinciples/T3-Q2-depmap-bcl2family.csv` | DepMap CRISPR-knockout gene effect for `BCL2L1, BCL2L2, MCL1, BAX, BAK1` in the five lines | already fetched; do not re-fetch |
| `aiscientist/track1-firstprinciples/T3-Q2-literature-records.csv` | one row per curated literature claim, with `source`, `read_method`, `what_this_source_cannot_say` | hand-curated; treat as data |
| `aiscientist/track1-firstprinciples/T3-Q2-cellosaurus/*.txt` | the five raw Cellosaurus records | offline copies of the primary records |

`cell_line` takes exactly these five values: `HAP1`, `MELJUSO`, `OVCAR8`, `HA1E`, `A375`.

To refetch DepMap values if ever needed, the open route is the Open Targets Platform GraphQL endpoint
`https://api.platform.opentargets.org/api/v4/graphql`, field `target.depMapEssentiality.screens`
(`depmapId`, `cellLineName`, `geneEffect`, `expression`), with Ensembl gene identifiers
`ENSG00000171552` BCL2L1, `ENSG00000143384` MCL1, `ENSG00000129473` BCL2L2, `ENSG00000087088` BAX,
`ENSG00000030110` BAK1. **Do not** use `https://depmap.org/portal/api/...`: it returns a bot-check page
and the standing rule is to stop there. The response is about 1 MB, so stream it to a file and filter by
DepMap identifier; do not hold it in memory as JSON text.

Our five lines' DepMap identifiers: `HAP1` ACH-002475, `A375` ACH-000219, `MELJUSO` ACH-000881,
`OVCAR8` ACH-000696, `HA1E` ACH-001310.

---

## 2. The rebuild script: exact procedure

Write `aiscientist/track3-network/build_cell_line_switch.py`. Run every Python pass as
`python -P <script> <data path>` from a directory that is **not** the data directory.

### 2.1 Build the two nulls, per `(cell_line, editor)`

```
ntc  = rows where category == 'No Mutation', DEDUPLICATED on guide_id
silent_panel = rows where category == 'Silent'
```

**The deduplication is mandatory and is the easiest thing to get wrong.** The curated table repeats the
same 671 non-targeting guides inside each of the 47 per-gene files, so a naive filter returns 31,537
rows per line where there are 671 distinct guides. Omitting the dedupe shrinks every interval by about
√47 ≈ 6.9.

Assert: `len(ntc) == 671` for every `(cell_line, editor)` except `('A375','be4')`, where it is 669.
If an assertion fails, stop; do not proceed with a wrong null.

For each null record `center = median(LFC)`, `scale = 1.4826 * median(|LFC - median(LFC)|)` (the
median absolute deviation rescaled so it estimates a standard deviation for a normal distribution; used
instead of the plain standard deviation because a few strongly depleting guides should not widen the
noise floor).

### 2.2 Per-line dynamic range

```
eef2_range(line, editor) = mean(LFC | gene=='EEF2', category=='Silent')
                         - mean(LFC | gene=='EEF2', category=='Missense')
```

Expected values, BE3: HAP1 0.6628, MELJUSO 0.4382, OVCAR8 0.4160, HA1E 0.3015, A375 0.1176. Treat a
deviation beyond ±0.01 as a sign the input changed, and stop.

EEF2 encodes eukaryotic translation elongation factor 2 and is the screen's designed indispensable
positive control, so this quantity is how far the screen can push a gene the cell certainly needs. It is
the denominator that removes the per-line sensitivity difference.

### 2.3 The matched contrast, per `(gene, cell_line, editor, category)`

Use `editor == 'be3'` for all five-line comparisons. BE4 exists only for A375.

```
matched_diff = mean(LFC | gene, line, category) - mean(LFC | gene, line, category=='Silent')
```

The silent guides must be **that gene's own**, in **that line**. A panel-wide silent mean is wrong and
reverses the sign for three of the eight apoptosis genes.

Bootstrap the interval: 5,000 iterations, resample each group independently with replacement, take the
2.5th and 97.5th percentiles of the difference of means. Seed 20261202 so the table is reproducible.

### 2.4 The sensitivity-free statistic

```
R(gene, line, category) = -matched_diff(gene, line, category) / eef2_range(line, 'be3')
```

Bootstrap **all four** groups jointly (gene category, gene silent, EEF2 missense, EEF2 silent) with
10,000 iterations. Resampling the denominator is not optional: A375's denominator is 0.1176 LFC, and
holding it fixed produces an interval that is far too narrow and would reverse this spec's conclusion.

### 2.5 Report categories separately

`Missense` and `Nonsense` are separate rows, never pooled. Stop-gains have confounded three separate
results in this project (`DECISIONS.md` D-024); here they carry the whole signal while missense carries
none, so pooling destroys the result in both directions at once.

### 2.6 Emit the table

One row per cell line, 32 columns. Column names, order and semantics are fixed by the existing file
`aiscientist/track3-network/data/cell_line_switch.csv` — read its header and match it exactly. The
thirteen prose columns Q2 was asked for are `cell_line`, `p53_status`, `p53_source`,
`p53_read_method`, `bax_bak_status`, `bcl2_family_dependency_measured`,
`bcl2_family_dependency_cited`, `primed_verdict`, `routes_enabled`, `routes_vetoed`,
`disagreement_between_measured_and_cited`, plus `cellosaurus_ac` and `depmap_id`. The nineteen numeric
columns carry the same facts without prose; **your code should read those, not parse the English.**

`bcl2_family_dependency_measured` must carry its scale inside the cell. A number without its measure is
not admissible in this project.

---

## 3. The skill's interface

```python
def route_permitted(cell_line: str, route_requirement: str) -> dict
```

`route_requirement` is one of a closed vocabulary. Nothing outside it is answered:

| requirement | meaning |
|---|---|
| `p53_transcriptional_response` | the route needs p53 to switch genes on |
| `bax_bak_pore_formation` | the route ends in BAX/BAK releasing cytochrome c |
| `bcl2_family_brake_removal` | the route works by taking a brake (BCL-xL, MCL1, BCL-w) off BAX/BAK |
| `extrinsic_death_receptor` | the route starts at FAS or a TRAIL receptor outside the cell |
| `cdkn2a_p16_function` | the route needs the p16 cell-cycle brake |

Return value:

```python
{
  "verdict": "permitted" | "vetoed" | "unknown",
  "provisional": bool,          # True where the mechanism step is SECONDHAND
  "reason": str,                # one sentence, names the molecule
  "source": str,                # the primary record
  "read_method": str,           # FULL | PART | ABSTRACT | SECONDHAND | NOT-OPENED
  "rests_on": "measured" | "cited",
  "cannot_say": str             # what this verdict does NOT cover
}
```

### 3.1 The lookup table the skill implements

| line | `p53_transcriptional_response` | `bax_bak_pore_formation` | `bcl2_family_brake_removal` | `cdkn2a_p16_function` |
|---|---|---|---|---|
| HAP1 | **vetoed** — TP53 p.Ser215Gly, hemizygous | permitted | permitted (DepMap BCL2L1 −1.32) | unknown |
| OVCAR8 | **vetoed** — TP53 c.376-1G>A splice, homozygous | permitted | permitted (DepMap BCL2L1 −0.80) | unknown |
| HA1E | **vetoed, `provisional=True`** — SV40 large T antigen integrated | permitted | permitted (DepMap BCL2L1 −1.46, the strongest of the five) | unknown |
| A375 | **permitted** — functionally p53-competent (Wu 2018) | permitted | **vetoed** (DepMap BCL2L1 −0.24, no dependency) | **vetoed** — CDKN2A p.Glu61Ter/p.Glu69Ter homozygous |
| MELJUSO | **unknown** — Cellosaurus silent on TP53, no functional assay found | permitted | permitted (DepMap BCL2L1 −0.97) | **vetoed** — CDKN2A homozygous deletion |

`extrinsic_death_receptor`: `permitted` for HA1E only (Lu 2004 measured TRAIL-induced apoptosis in it);
`unknown` for the other four — our screen's FAS and TNFSF10 numbers reverse sign under the matched
background and so establish nothing (see §6.4).

### 3.2 Three rules the code must enforce

- **`unknown` is a first-class answer and must never be collapsed to `permitted`.** MELJUSO's p53 status
  rests on a record that is *silent* on TP53, and silence is not a wild-type call.
- **`provisional=True` must propagate** to any caller. HA1E's p53 veto is the one load-bearing claim in
  this table whose mechanism step was not read from a primary functional record.
- **`rests_on` is `"cited"` for every brake-removal verdict.** Our own screen cannot rank the lines
  (§6.1). A verdict that says `"measured"` for brake removal is a bug.

---

## 4. Outputs

| path | contents |
|---|---|
| `aiscientist/track3-network/data/cell_line_switch.csv` | the 5-row table, rebuilt |
| `aiscientist/track3-network/data/T3-Q2-depmap-bcl2family.csv` | the DepMap extraction |
| `aiscientist/skills/cell_line_switch.py` | the skill |
| `aiscientist/skills/cell_line_switch.md` | what it is grounded in and what it cannot say — copy §6 |
| the harness adapter | exposes `route_permitted` as a tool the box's agent can call |

---

## 5. Tests you must write, and the numbers they assert

Regression tests on the rebuild (all BE3, all against the gene's own silent guides in the same line):

1. `len(ntc) == 671` per `(cell_line, editor)`, except `('A375','be4') == 669`.
2. `eef2_range` matches §2.2 to ±0.01.
3. **BCL2L1 stop-gain** matched diff: HAP1 −1.386, MELJUSO −0.960, OVCAR8 −1.484, HA1E −0.727,
   A375 −0.273, each ±0.01. n = 11 stop-gain guides, 23 silent guides, in every line.
4. **BCL2L1 missense** matched diff: HAP1 −0.133, A375 −0.021, ±0.01; and **every line's bootstrap
   interval includes zero**. n = 31.
5. **R for BCL2L1 stop-gains**: 2.09, 2.19, 3.57, 2.41, 2.32 ±0.15 for HAP1, MELJUSO, OVCAR8, HA1E,
   A375; and **every interval overlaps every other interval**. A test that finds them separated means
   the denominator was not resampled.
6. **The consistency check**: BAX stop-gain matched diff is **positive** with an interval excluding zero
   in all five lines. HAP1 +0.290 [+0.096, +0.488], ±0.01 on the point estimate.
7. **The sign-reversal guard**: `TNFSF10` stop-gains are **positive** against their own silent guides
   (+0.554 HAP1) and **negative** against the panel-wide mean. If your code gives a negative matched
   value, you used the panel-wide silent null. This is the single highest-value test in the list.
8. **Low-n guards**: `MCL1` has exactly 1 stop-gain guide and `PMAIP1` exactly 2 silent guides. The code
   must emit `NaN` and a `low_n` flag for both, never a number.
9. Skill: `route_permitted('HA1E', 'p53_transcriptional_response')` returns `verdict == 'vetoed'` **and**
   `provisional is True`.
10. Skill: `route_permitted('MELJUSO', 'p53_transcriptional_response')` returns `'unknown'`.
11. Skill: every `bcl2_family_brake_removal` verdict has `rests_on == 'cited'`.

**Leakage test, and it decides whether the skill ships.** The veto must not predict the label through
guide count. Compute the Spearman correlation of the veto (as a 0/1 mask over rows) with `n_guides`, and
the missense-only Matthews correlation coefficient of the mask used **alone** as a fatal/tolerated
classifier, per gene. `DECISIONS.md` D-051 records that "fatal if and only if one guide" scores MCC
+0.8662 on the three-valued label with zero false positives, so a mask that quietly tracks guide count
will look excellent and have discovered nothing. The veto is per *cell line*, not per row, so it should
correlate with guide count at essentially zero; if it does not, something in the implementation is
reading the label. Report the number whatever it says.

---

## 6. What the skill CANNOT say — put this in `cell_line_switch.md` verbatim

1. **It cannot say which line is primed for apoptosis from our own screen.** Q2's kill criterion fired.
   Our per-line contrast vanishes once each line's own dynamic range is divided out: BCL2L1 stop-gain
   R = 2.09 [1.48, 3.02] HAP1, 2.19 [1.39, 3.51] MELJUSO, 3.57 [2.30, 5.72] OVCAR8, 2.41 [1.30, 4.38]
   HA1E, 2.32 [−0.73, 13.77] A375, and the between-line difference versus A375 excludes zero for none of
   the four comparisons. The missense contrast is flat and no line's interval excludes zero. **The
   switch rests on citation (DepMap CRISPR knockout), not on our measurement**, and every row says so.
2. **It cannot say A375 is unprimed.** A375's own screen cannot measure its BCL-xL dependency either way
   — its dynamic range is 0.118 LFC and its interval is [−0.73, +13.77]. "Not dependent" and "not
   measurable" give the same near-zero number and mean opposite things. That is D-045's one-sided-data
   problem reappearing one level up, at the scale of a between-line contrast.
3. **It cannot say any line is primed in the technical sense.** Priming means BAX and BAK are loaded and
   only a brake holds them; the measurement for that is BH3 profiling. **Zero** BH3-profiling records
   were found for any of the five lines — **measure of that zero:** two PubMed queries on 2026-12-02 over
   titles and abstracts only, no full text, no supplementary tables, no Gene Expression Omnibus, no
   preprint server. BH3 profiling is usually published inside a supplementary table, which that search
   could not see. What the table carries instead is *dependency*, which is consistent with priming but
   is not a measurement of it.
4. **It cannot say anything about the extrinsic route in four of five lines.** FAS, TNFSF10 and PMAIP1
   appear to deplete in the raw table and **reverse sign** against their own silent guides (TNFSF10
   stop-gains +0.554 to +0.734). The raw depletion was a property of those loci, shared by their silent
   guides. What that locus property *is* — bystander editing, a splice effect, guide toxicity — is not
   established, and nothing here separates the three.
5. **It cannot distinguish death from arrest, senescence, differentiation or slower division.** Neither
   our screen nor DepMap can: both count barcodes (D-018). A cell dividing at 90% of control loses the
   same share as one that dies. Every "route enabled" is a route to *disappearing from a pooled screen*.
6. **It cannot say which residue matters.** DepMap gene effect is a whole-gene knockout number. A line
   needing BCL-xL protein says nothing about which residue of BCL-xL matters, and nothing at all about
   which residue of BRCA1, HNRNPU or MED12 matters. This is a veto on route classes, never a predictor
   of per-residue lethality.
7. **It cannot claim p53 status for MEL-JUSO**, and it must not infer one. Cellosaurus is *silent* on
   TP53 for MEL-JUSO and A375, and that resource curates selected reported variants rather than an
   exhaustive exome. For A375 two functional papers fill the gap, but they share the MDM2/MDM4
   reactivation paradigm, so under D-034's rule they are closer to one estimate than two.
8. **HAP1's p53 veto is an inference, not an assay.** TP53 p.Ser215Gly is hemizygous in a near-haploid
   line and Ser215 sits in the DNA-binding domain, so loss of function is a strong inference from residue
   position. No functional p53 assay for HAP1 was located, and the Cellosaurus entry carries no PubMed
   citation, only ClinVar VCV000265337.
9. **HA1E's p53 veto is PROVISIONAL.** SV40 large T antigen is confirmed present (Cellosaurus FULL, plus
   Lu 2004 at ABSTRACT confirming the construction independently). The step from *large T present* to
   *p53 cannot act* was **not** read from a primary functional record in this unit: PubMed holds no
   abstract for Lane & Crawford 1979, so only its title was available, and Linzer & Levine 1979
   (ABSTRACT) describes co-precipitating a 54-kilodalton protein with large T without naming it p53 or
   testing its function. The mechanism is textbook and almost certainly right; it is SECONDHAND here.
   And it is narrow: Lu 2004 reports TRAIL kills HA1E through both the mitochondrion-dependent and
   -independent routes, so HA1E's intrinsic machinery is competent and DepMap makes it the **most**
   BCL-xL-dependent of the five. Only **p53-dependent** routes are vetoed there.
10. **What the checks that passed do not cover.** The matched-background test does not control for
    position within the gene: if a gene's silent guides cluster in a different region from its stop-gain
    guides, a regional effect survives it. It does not control for `n_edits` — 28.4% of mutation-bearing
    guide rows make more than one edit, so some LFC is not attributable to the annotated change at all
    (Q1 owns that correction; this unit did not apply it). And the bootstrap intervals are over
    **guides**, not biological replicates, so they measure guide-to-guide spread, not experiment-to-
    experiment reproducibility.
11. **The DepMap numbers reached this table through one intermediary and were not independently
    checked.** DepMap's own portal API was **NOT-OPENED** — it returned a page titled
    "DepMap — Verification", a bot check, and the standing rule is to stop. Values came via the Open
    Targets Platform. Licence: Open Targets output CC0, underlying DepMap CRISPR data CC BY 4.0; no raw
    DepMap file was redistributed.
12. **An accession in the Track 3 king's plan is wrong, and code must not use it.** The plan lists HA1E
    as CVCL_WS52. CVCL_WS52 is `R1-Oct4-EGFP`, a **mouse** embryonic stem cell line
    (`OX NCBI_TaxID=10090`). HA1E is **CVCL_VU89**. The raw record is saved at
    `T3-Q2-cellosaurus/CVCL_WS52.txt` so the error is checkable rather than asserted.

---

## 7. Failure modes, in the order you will hit them

| failure | symptom | what to do |
|---|---|---|
| non-targeting controls not deduplicated | `len(ntc)` is 31,537; every interval about 6.9x too narrow; A375's BCL2L1 contrast looks significant | dedupe on `guide_id`; the assertion in §5.1 catches it |
| panel-wide silent null used instead of the gene's own | TNFSF10 and PMAIP1 come out **depleting**; FAS looks like a real dependency | use the gene's own silent guides in the same line; test §5.7 catches it |
| missense and stop-gains pooled | a mid-sized per-line effect appears that is neither group's | keep them separate, always (D-024) |
| bootstrap denominator held fixed | the five R intervals separate, A375 looks clearly different, and the spec's conclusion inverts | resample all four groups; test §5.5 catches it |
| `MCL1` or `PMAIP1` quoted as a dependency | HAP1 MCL1 reads −2.27 off **one** guide | emit `NaN` + `low_n`; this is the YAP1 trap of D-308 |
| DepMap portal fetched directly | an HTML page titled "DepMap — Verification" parsed as JSON | use Open Targets; never attempt to pass a bot check |
| Cellosaurus silence read as wild type | MEL-JUSO returned as p53-competent | `unknown`; §3.2 rule 1 |
| `LFC` read as text | silent coercion failures, means computed from a subset | `pd.to_numeric(..., errors='coerce')` then `dropna`, and assert the surviving row count |
| the prose columns parsed by code | breaks the moment wording changes | read the nineteen numeric columns |
| run against the test box | voids the skill | develop on `ffff-val`; never read `ffff-proto5/private/` |
| machine at HALT | the shared box is near its limit | `powershell -NoProfile -File D:\Users\ashenoy00000\.pycharm\Master_Session_Maker\global\resource-guard.ps1`; stop on HALT, re-check between units; C: is short of space, so write nothing large |

## 8. The prespecified test this queen owes the next one

Q2 states the prediction; **Q3 tests it**, once the route bank exists. The prediction, in the form that
can actually be tested given §6.1:

> Rank the five lines by **DepMap BCL2L1 gene effect** — HA1E −1.46, HAP1 −1.32, MELJUSO −0.97,
> OVCAR8 −0.80, A375 −0.24. Among changes that are fatal in a line, the fraction whose Q3 route ends in
> BAX/BAK release should rise with that ranking, and should be lowest in A375.

Two things make this a weaker test than it looks, and both must be reported with the result. The
ranking is **cited**, not measured by us, so a failure could be DepMap's ordering rather than the
prediction. And the per-line fatal sets differ in composition, so the comparison must be made **within
one gene at a time** — holding off one confound at a time produced two *opposite* statistically
significant answers from the same rows in D-204.
