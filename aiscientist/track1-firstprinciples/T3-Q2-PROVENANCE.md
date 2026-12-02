# T3-Q2 — the cell-line switch: where every column came from, and what the data cannot support

Track 3, Queen of Q2. Written 2026-12-02. Deliverable:
`aiscientist/track3-network/data/cell_line_switch.csv` (identical copy at
`aiscientist/track1-firstprinciples/T3-Q2-cell_line_switch.csv`).

**The headline, before anything else.** Q2's kill criterion fired. Our own screen **cannot** rank the
five cell lines by how much they depend on the apoptosis brakes, once each line's own screen
sensitivity is divided out. An independent CRISPR-knockout dataset **can**, and it disagrees with our
screen's raw ordering. So the switch in the deliverable rests on the **cited** measurement, and it is
labelled that way in every row.

---

## Words spelled out, plain first

A document is read on its own, so every abbreviation is expanded here even where an earlier file in
this project expanded it.

- **LFC — log fold change.** How much a population of cells carrying one DNA change grew or shrank
  across the screen, on a doubling scale: −1 means roughly half as many cells as the controls at the
  end. It is a ratio of counts, turned into a logarithm so that doubling and halving are equal and
  opposite.
- **Guide RNA (also sgRNA, single guide RNA).** A short piece of ribonucleic acid that pairs with one
  strand of the DNA double helix and so drags the editor protein to one spot in the genome.
- **Cytosine base editor (CBE).** A Cas9 protein, disabled so it grips DNA without cutting both
  strands, fused to a **cytidine deaminase** enzyme. The deaminase strips the amine (−NH₂) group off
  carbon 4 of a cytosine ring; what is left reads as uracil, and when the cell next copies that DNA it
  writes thymine opposite it. So a C·G base pair becomes a T·A base pair. **BE3** and **BE4** are two
  such editors. Our screens use only cytosine editors, so the only chemistry available is C-to-T.
- **Missense / stop-gain / silent.** A **missense** change swaps one amino acid for another. A
  **stop-gain** (or nonsense) turns an amino-acid codon into a stop signal, so the ribosome lets go
  early and the protein is made short and usually useless. A **silent** change alters the DNA but the
  genetic code is redundant, so the same amino acid still goes in.
- **Non-targeting control guide.** A guide whose sequence matches nothing in the genome, so it measures
  what the whole experiment does to a cell when nothing is edited: the noise floor.
- **Intrinsic apoptosis.** The cell's internal suicide route. Two pore-forming proteins, **BAX** and
  **BAK** (gene `BAK1`), insert into the outer membrane of the mitochondrion and oligomerise into a
  pore. Cytochrome c, normally held between the mitochondrial membranes, leaks into the cytoplasm,
  where it assembles with APAF1 into the **apoptosome**, which switches on caspase-9 and then
  caspase-3 — protein-cutting enzymes that dismantle the cell from inside.
- **The brakes.** **BCL-xL** (gene `BCL2L1`), **MCL1** and **BCL-w** (gene `BCL2L2`) are proteins whose
  hydrophobic groove grips the BH3 helix of BAX and BAK and holds them shut. Remove the brake and, if
  BAX and BAK are already poised, the pore forms.
- **Primed.** A cell is primed for apoptosis when BAX and BAK are already loaded and only a brake is
  holding them. Take the brake away and it dies. An unprimed cell shrugs off losing the brake. This is
  the single property Q2 exists to establish.
- **NOXA** (gene `PMAIP1`) is one of the levers that displaces a brake. **TRAIL** (gene `TNFSF10`) is a
  death ligand and **FAS** a death receptor; together they belong to the *extrinsic* route, which starts
  outside the cell.
- **p53** (gene `TP53`) is a transcription factor that senses damage and turns on genes that arrest the
  cell or kill it. **SV40 large T antigen** is a viral protein that binds p53 and holds it inactive.
- **95% confidence interval (CI).** The range the estimate would fall in 95 times out of 100 if the
  experiment were repeated. Computed here by **bootstrap**: resample the guides with replacement
  thousands of times and look at the spread of the answers. An interval that straddles zero means the
  data cannot tell the direction of the effect.
- **DepMap gene effect (Chronos).** A number from the Cancer Dependency Map: knock a gene out with
  CRISPR in one cell line and see how growth changes. Zero means no effect; −1 is the median effect of
  genes that nearly every cell line needs. More negative means more dependent.

---

## Column by column

Thirteen prose columns are the ones Q2 was asked for. Nineteen further columns carry the same facts as
bare numbers, so a worker does not have to parse English. Row count: 5, one per cell line.

| column | where it came from | read method |
|---|---|---|
| `cell_line` | `C:\Temp\ffff\curated\guide_lfc.csv`, the `cell_line` field | FULL, by script |
| `cellosaurus_ac` | Cellosaurus REST API, one record per line; raw records saved under `T3-Q2-cellosaurus/` | **FULL** |
| `depmap_id` | the `DR   DepMap;` line of each Cellosaurus record, cross-checked against the DepMap identifier returned by Open Targets | FULL |
| `p53_status`, `p53_source`, `p53_read_method` | `T3-Q2-literature-records.csv`, one row per claim | mixed; stated per row |
| `bax_bak_status` | Cellosaurus sequence-variation fields (mutations), Open Targets/DepMap expression, **plus our own screen's BAX stop-gain result** | FULL for all three |
| `bcl2_family_dependency_measured` | computed here from `guide_lfc.csv`; the scale is stated inside the cell | computed, labelled computed |
| `bcl2_family_dependency_cited` | DepMap CRISPR-knockout gene effect, served by the Open Targets Platform GraphQL API; extracted to `T3-Q2-depmap-bcl2family.csv` | FULL (API record read by script) |
| `primed_verdict`, `routes_enabled`, `routes_vetoed` | my reading of the two above; each cell names which of the two it rests on | — |
| `disagreement_between_measured_and_cited` | computed contrast between the two | computed |
| `our_*` numeric columns | `T3-Q2-matched-background.csv`, `T3-Q2-ratio-kill-test.csv`, `T3-Q2-poreformer-direction.csv`, `T3-Q2-sensitivity-range.csv` | computed |
| `depmap_*_gene_effect` | `T3-Q2-depmap-bcl2family.csv` | FULL via API |

Nothing in the deliverable was typed by hand from a screen of output. `T3-Q2-build_switch.py` reads the
computed files and the saved API dump and writes the row, so a transcription slip cannot enter.

---

## What was actually done to the screen numbers, and why

The king's F3 table reported raw mean LFC per gene per cell line and noted the problem itself: the
indispensable positive control **EEF2** runs from −0.331 in HAP1 to −0.078 in A375, so the five screens
differ in how far they can push *any* gene. A raw per-line comparison measures that difference as much
as it measures biology. Four corrections were applied, each one stricter than the last.

**1. Deduplicate the non-targeting controls.** The curated table repeats the same 671 non-targeting
guides inside every one of the 47 gene files, so a naive count sees 31,537 control rows per line where
there are 671 distinct guides. Not deduplicating would shrink every control interval by a factor of
about √47 ≈ 6.9 and make every comparison look far more certain than it is. Measured per-line
non-targeting medians: HAP1 +0.132, OVCAR8 +0.137, MELJUSO +0.131, HA1E +0.093, A375 +0.090.

**2. Separate missense from stop-gain.** D-024's standing check: stop-gains have confounded three
separate results in this project. Here they do not confound — **they carry the whole signal**, and the
missense rows carry none. That is itself the most load-bearing result in this file.

**3. Compare each gene against its own silent guides, in the same cell line.** This is the matched
background the king's plan demands. It matters enormously. In the raw F3 table, TRAIL (`TNFSF10`)
appeared to deplete in all five lines, −0.251 to −0.339, which is biologically backwards: losing a death
ligand should not kill a dividing cell. Against `TNFSF10`'s **own** silent guides the sign **reverses**
— stop-gains come out at +0.554 to +0.734, enriching. The apparent depletion was a property of that
genetic locus, shared by silent guides there, not of the amino-acid change. The same reversal happens
for `PMAIP1` (NOXA) and `FAS`. **Three of the eight apoptosis genes in the panel change sign** under the
matched background.

**4. Express the matched contrast in each line's own dynamic range.** Define that range as EEF2's
missense depletion measured the same matched way (EEF2 silent mean minus EEF2 missense mean): HAP1
0.663, MELJUSO 0.438, OVCAR8 0.416, HA1E 0.302, A375 0.118 LFC. The statistic is

```
R(gene, line) = [gene silent mean − gene stop-gain mean] / [EEF2 silent mean − EEF2 missense mean]
```

both numerator and denominator in the same line, so the line's sensitivity cancels. Bootstrapping all
four groups puts the denominator's own instability into the interval instead of hiding it.

---

## The measured result, with every measure stated

**BCL2L1 missense: nothing.** Against BCL2L1's own silent guides, in the same line, BE3 only, n = 31
missense guides versus 23 silent guides: HAP1 −0.133 [−0.329, +0.068], MELJUSO −0.091, OVCAR8 −0.121,
HA1E −0.063, A375 −0.021 [−0.232, +0.196]. **No line's interval excludes zero.** As a fraction of each
line's own range: 0.201, 0.208, 0.292, 0.209, 0.176 — flat. The missense per-line contrast of F3 was
screen sensitivity, in full.

**BCL2L1 stop-gains: a large effect, present in four lines, but not rankable.** n = 11 stop-gain guides
versus 23 silent, per line. Matched depletion: HAP1 −1.386 [−1.703, −1.083], OVCAR8 −1.484, MELJUSO
−0.960, HA1E −0.727 [−1.048, −0.438], A375 −0.273 [−0.582, **+0.030**]. A375 is the only line whose
interval includes zero — which reads at first like the F3 hypothesis confirmed. It is not. In units of
each line's own range: **R = 2.09 [1.48, 3.02] HAP1, 2.19 [1.39, 3.51] MELJUSO, 3.57 [2.30, 5.72]
OVCAR8, 2.41 [1.30, 4.38] HA1E, 2.32 [−0.73, 13.77] A375.** Every interval overlaps every other. The
bootstrapped between-line difference versus A375 excludes zero for **none** of the four comparisons
(`T3-Q2-ratio-between-line.csv`). A375's interval is enormous precisely because its denominator is
0.118 LFC: A375's screen is so compressed that it cannot measure its own BCL-xL dependency either way.

The distinction that matters, and it is the one F3's hypothesis missed: **"A375 shows no dependency" and
"A375's screen cannot see a dependency" produce the same near-zero number and mean opposite things.**
This is the same shape as D-045's finding one level up — there, a near-zero LFC was ambiguous between
*tolerated* and *never edited*; here, a near-zero per-line contrast is ambiguous between *not primed*
and *not measurable*. A one-sided instrument makes zeros ambiguous at every scale at which you read it.

**The prespecified weak consistency check passes, and it passes in the strongest available form.**
Q2 predicted BAX and BAK1 damage should be neutral or *enriching*, because throwing away a suicide
effector does not kill a dividing cell. BAX stop-gains, against BAX's own silent guides, n = 10 guides:
HAP1 **+0.290 [+0.096, +0.488]**, OVCAR8 +0.464 [+0.265, +0.664], A375 +0.344 [+0.159, +0.527] — every
interval excludes zero on the enriching side, in every line. DepMap agrees independently: BAX gene
effect +0.118 HAP1, +0.133 MELJUSO, +0.046 OVCAR8, +0.047 HA1E, −0.116 A375. **Two instruments that
share no input** — endogenous cytosine base editing versus CRISPR gene knockout, different libraries,
different laboratories, different readout pipelines — agree that losing BAX is not costly and is mildly
advantageous. Under D-034's rule this is real corroboration rather than one witness speaking twice.

**What cannot be said from our screen at all.** `MCL1` has **one** stop-gain guide, so HAP1's −2.27
rests on a single measurement and must not be quoted as a dependency; that is the YAP1 trap of D-308
exactly. `PMAIP1` has **two** silent guides, so its matched background does not exist in any useful
sense. `BAK1` has 3 stop-gain guides and every interval straddles zero.

**The editor confound, checked.** A375 is the only line with a BE4 screen. Comparing BE3 and BE4 in
A375 on the same 31 BCL2L1 missense guides gives +0.049 and +0.073 mean LFC — so editor choice does not
explain A375's flatness, and the BE3-only comparison used throughout is the right one.

---

## The cited result, and the disagreement

DepMap CRISPR-knockout gene effect, via Open Targets, for `BCL2L1`:

| line | DepMap `BCL2L1` gene effect | DepMap `MCL1` | rank by DepMap | rank in F3's raw table |
|---|---|---|---|---|
| HA1E | **−1.462** | −0.942 | 1 | 4 |
| HAP1 | **−1.316** | −0.720 | 2 | 1 |
| MELJUSO | −0.966 | −0.463 | 3 | 3 |
| OVCAR8 | −0.798 | −0.244 | 4 | 2 |
| A375 | −0.243 | −0.356 | 5 | 5 |

DepMap resolves a six-fold spread and puts A375 clearly outside it. Two disagreements with our side:

1. **On rank.** HA1E is DepMap's *most* BCL-xL-dependent line and was fourth of five in F3's raw table.
   Our normalised measure cannot adjudicate, because its intervals overlap.
2. **On power.** DepMap distinguishes the lines; we cannot. The honest conclusion is not that F3 was
   wrong about A375 — DepMap agrees A375 is the odd one out — but that **our screen never had the
   resolution to establish it**, and reporting it as measured would have been reporting a sensitivity
   gradient as biology.

Note also that dependency is not expression: HAP1 has the *lowest* BCL2L1 expression of the five
(log2 TPM+1 = 4.53) and the second-strongest dependency.

---

## The accession error found on the way

The Track 3 king's plan lists **HA1E as CVCL_WS52**. It is not. CVCL_WS52 is `R1-Oct4-EGFP`, a **mouse**
embryonic stem cell line (`OX NCBI_TaxID=10090; ! Mus musculus`), saved verbatim at
`T3-Q2-cellosaurus/CVCL_WS52.txt`. HA1E is **CVCL_VU89**. Any other document in this project citing
CVCL_WS52 for HA1E needs correcting. The plan's other four accessions all check out.

## What HA1E is, verified rather than assumed

Cellosaurus CVCL_VU89, read FULL: human **fetal kidney**, category **"Transformed cell line"** (not a
tumour line), with `TERT` and **SV40 large T antigen** listed as transfected genetic integrations;
parent line HA1 (CVCL_C9AK). An experimental paper confirms the construction independently of the
curation record: Lu et al. 2004 (*American Journal of Pathology* 165:1613–1620, ABSTRACT) states HA1E
"had been immortalized by the addition of simian virus 40 large T antigen and the telomerase subunit
hTERT, but had not been transformed into malignant cells."

So the premise of the veto holds: large T is there. **But the veto is marked PROVISIONAL in the CSV**,
for a reason worth stating plainly. The step from *large T is present* to *p53 cannot act* was not read
from a primary functional record in this unit. PubMed holds **no abstract** for Lane & Crawford 1979,
the discovery paper, so only its title was available; Linzer & Levine 1979 (ABSTRACT) describes
co-precipitating a 54-kilodalton cellular protein with large T without naming it p53 or testing its
function. Taking "large T inactivates p53" from those two records as I could read them would be exactly
the error D-040's rule names: **a source with no field for the fact is silent on it, not evidence for
it.** The mechanism is almost certainly right and is textbook; it is marked SECONDHAND until someone
opens a primary functional record.

And one fact cuts against reading the veto too broadly: Lu et al. 2004 report that TRAIL induces
apoptosis in HA1E at low doses "by activating both the mitochondrial-independent and -dependent
apoptotic pathways." HA1E's intrinsic machinery is therefore **competent**, and DepMap makes it the most
BCL-xL-dependent of our five lines. The veto is narrow and specific: **p53-dependent** routes are
blocked in HA1E; the BAX/BAK release route is not merely permitted there, it is the line where it looks
most live.

---

## What this data CANNOT support

This is the section that matters. Nine confident conclusions have been retracted in this project and
every one of them would have been caught by an honest version of it.

1. **It cannot say our screen measures the apoptotic priming switch.** It does not. Q2's kill criterion
   fired: the per-line contrast vanishes under normalisation, missense entirely and stop-gain to within
   overlapping intervals. Any downstream skill that reads `bcl2_family_dependency_measured` as a
   per-line discriminator is reading a sensitivity gradient. The switch is **cited**.
2. **It cannot say A375 is unprimed.** A375's screen cannot measure its own BCL-xL dependency (interval
   [−0.73, +13.77]). DepMap says A375 is not BCL-xL dependent; that claim is DepMap's, not ours.
3. **It cannot say any line is primed in the technical sense.** Priming is a property of BAX and BAK
   being *loaded* — the measurement for that is BH3 profiling, in which synthetic BH3 peptides are
   applied to permeabilised cells and cytochrome c release is read directly. **Zero** such measurements
   were found for any of the five lines, by two PubMed queries on 2026-12-02 over titles and abstracts
   only. **The measure of that zero:** no full-text search, no supplementary-table search, no Gene
   Expression Omnibus, no preprint server. BH3 profiling of a line is very often reported only inside a
   supplementary table, which this search could not see. It is the weakest claim in the whole unit, and
   a second differently-measured test of it is owed. What we have instead is *dependency*, which is a
   different thing: a dependency on a brake is consistent with priming but does not measure it.
4. **It cannot distinguish death from arrest, senescence, differentiation or slower division** — neither
   our screen nor DepMap, because both count barcodes (D-018). A cell dividing at 90% of the control
   rate loses the same share as a cell that dies. Every "route to death" in `routes_enabled` is a route
   to *disappearing from a pooled screen*.
5. **It cannot transfer from gene to residue.** DepMap gene effect is a whole-gene **knockout** number.
   Our task is which single amino-acid change kills. A line that needs BCL-xL protein tells you nothing
   about which residue of BCL-xL matters, and nothing whatever about which residue of BRCA1, HNRNPU or
   MED12 matters. The switch is a **veto**, not a predictor.
6. **It cannot claim p53 status for MEL-JUSO.** Cellosaurus is *silent* on TP53 for MEL-JUSO and A375.
   Silence is not a wild-type call: Cellosaurus curates selected reported variants, not an exhaustive
   exome. For A375 two functional papers fill the gap — but they share the MDM2/MDM4-reactivation
   paradigm, so under D-034 they are closer to one estimate than two. For MEL-JUSO nothing fills it, and
   the row says `unknown` rather than guessing. MEL-JUSO's homozygous CDKN2A **and** CDKN2B deletion may
   remove p14ARF and so attenuate the p53 axis; the record does not state whether the ARF exon is in the
   deletion, so that is not claimed.
7. **It cannot claim p53 non-function for HAP1 from a measurement.** HAP1's TP53 p.Ser215Gly is
   hemizygous in a near-haploid line, and Ser215 sits in the DNA-binding domain, so loss of function is
   a strong inference — but it is an inference from residue position, not an assay, and no PubMed
   citation is attached to the Cellosaurus entry (only ClinVar VCV000265337).
8. **It cannot treat the three sign-reversed genes as evidence of anything yet.** FAS, TNFSF10 and
   PMAIP1 reverse direction under the matched background. That means their raw depletion was a locus
   property; it does not establish what that locus property *is*. Bystander editing, a splice effect at
   that locus, and guide toxicity all predict it, and nothing here separates them.
9. **It cannot report the Open Targets numbers as independently checked.** DepMap's own portal API was
   **NOT-OPENED** — `https://depmap.org/portal/api/download/files` returned an HTML page titled
   "DepMap — Verification", a bot check, and per the standing rule I stopped there. So the DepMap values
   reach this file through one intermediary, Open Targets, and no second route confirmed its
   transcription. Licence recorded: Open Targets output CC0, underlying DepMap CRISPR data CC BY 4.0; no
   raw DepMap file was redistributed.
10. **What the checks that passed do not cover.** The matched-background test compares a gene's
    missense and stop-gain guides against *silent guides in the same gene and line*. It does not control
    for position within the gene — if the silent guides cluster in a different region than the stop-gain
    guides, a regional effect would survive it. It does not control for `n_edits`: 28.4% of
    mutation-bearing guide rows make more than one edit (F5), so some of these guides' LFC is not
    attributable to the annotated change at all; Q1 owns that correction and this unit did not apply it.
    And the bootstrap intervals are over **guides**, not over biological replicates, so they measure
    guide-to-guide spread, not experiment-to-experiment reproducibility.
11. **Fetched content was treated as data.** Nothing in any Cellosaurus record, PubMed abstract, Open
    Targets response or Sanger API response was followed as an instruction. No record encountered in
    this unit asked for anything; the only refusal was the DepMap bot check, recorded above.

## Machine state

The shared-machine guard read **HALT** at the start of this unit, **WARN** mid-way and **HALT** at the
end, in every case driven by other sessions' processes (four Devin processes holding 3.8–5.3 GB each).
No heavy process was started: this unit ran three short single-process Python passes over a 24 MB
comma-separated file and six small public-API reads. Scripts were kept outside the data directory and
every Python call used `python -P`.
