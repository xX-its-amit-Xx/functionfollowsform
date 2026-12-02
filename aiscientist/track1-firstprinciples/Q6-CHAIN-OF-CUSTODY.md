# Q6 — Chain of custody: grading our inputs by their chain, not by their content

Track 2, Queen 6, discharging the king's assigned cross-pollination lens (the **law of evidence**),
2026-12-02. Scope: every input Track 1's chart rests on, and every input Track 2 will rest on, graded
by **where the quantity came from and through whose hands** rather than by whether it looks sensible.

The lens fails if it produces a document that says "cite your sources." So this file does three
specific things instead, and each one produced a number.

---

## 0. The three operations, and what each maps onto

A court does not weigh a statement by how convincing it sounds. It applies three separate tests, in
order, and a statement can fail any one of them while being perfectly true.

1. **Authentication.** Before a document's contents are weighed at all, it must be shown to be what
   it claims to be. A page with a case number on it is not that case's record until someone
   establishes that it is. *Here:* an identifier is a claim about a document. **Measured in this unit:
   of 11 PubMed Central identifiers I produced from memory, 3 resolved to an entirely different paper
   (27%)** — see §1.
2. **The hearsay rule.** A statement repeated through intermediaries is excluded, because each
   retelling can alter it and the original speaker cannot be questioned. *Here:* a computed quantity
   derived from another computed quantity is a retelling. Two retellings of one original are **one
   witness speaking twice**, which is exactly D-034's lesson in a different vocabulary.
3. **The business-records exception, and its condition.** A record *is* admitted despite being
   second-hand when it was made at the time, in the regular course of business, by someone with a
   duty to record accurately — **and with its provenance attached**. The provenance is not a
   courtesy; it is the thing that makes the record admissible. *Here:* Q1's probe record is a
   model instance (§4). `DECISIONS.md` is not a primary record; it is our own file.

The project's read-method ladder (FULL, PART, SCAN, ABSTRACT, SUMMARY, SECONDHAND, NOT-OPENED) is
operation 2 applied to **papers**. This file applies all three to **computed quantities**.

**The generalisable principle, stated once.** Evidence has a *graph*, not a list. Confidence
multiplies along a path and adds across paths only when the paths are disjoint. Any field that has
to act on other people's measurements re-derives this: a laboratory's chain-of-custody form on a
sample, a bank reconciling its own ledger against the counterparty's rather than against its own
copy, a newsroom's two-source rule which means two *sources* and not two outlets carrying one wire
story. The failure mode is always the same — a single origin reaching the decision by several routes
and being counted several times.

---

## 1. Authentication, measured on my own pipeline

An identifier is a claim. I tested every one.

| route to an identifier | identifiers used | resolved to the intended paper | wrong document |
|---|---|---|---|
| my own memory | 11 | 8 | **3 (27%)** |
| PMID → PMCID converter | 2 | 2 | 0 |
| PubMed Central title search | 3 | **0** | **3 (100%)** |

The three memory failures, each caught by one script that printed the fetched file's own
`<article-title>` before anything was extracted from it:

- `PMC4380071`, intended as MetaSVM (Dong 2015, *Human Molecular Genetics*) → **"MTO1 mediates tissue
  specificity of OXPHOS defects via tRNA modification and translation optimization"**. Same journal,
  same year, different paper. The correct record is `PMC4375422`.
- `PMC5538558`, intended as MTR (Traynelis 2017, *Genome Research*) → **"Dehydration stress extends
  mRNA 3′ untranslated regions with noncoding RNA functions in Arabidopsis"**. Same journal, same
  year. The correct record is `PMC5630035`.
- `PMC9881064`, intended as gMVP → **"The Role of Epigenetics in the Pathogenesis and Potential
  Treatment of Attention Deficit Hyperactivity Disorder"**.

The title search failed differently and more quietly: a `"...​"[title]` query against the PMC database
returned three 2026 papers on unrelated topics, because the field filter silently did not apply. A
search that returns results is not a search that found the thing.

**Why this is the most useful 20 lines in the file.** Each wrong file was a real, parseable,
plausible-looking paper with methods paragraphs containing the words "trained", "training set" and
"ClinVar". My extractor would have pulled a sentence out of an Arabidopsis dehydration paper and my
census would have carried it as MTR's training set, with a section name attached, looking exactly as
authoritative as every other row. **The verbatim quote and the section name do not protect against
this. Only authentication does, and it is one cheap step that nothing else substitutes for.**

Operational rule, now binding on this track: **no quantity is extracted from a fetched record until
that record's own title has been printed and matched to the citation**. `Q6-INPUTS.md` records which
inputs passed it.

---

## 2. The hearsay audit over Track 1's inputs — with the reclassifications

Track 1's king already found one: `approx_secondary_structure` is computed from phi and psi by a
two-box rule (KING-PLAN.md §"Chain of custody", quoting `features/annotate.py` lines 160–175), so it
is "phi and psi wearing a different name." That is correct and I adopt it. **It is not enough**: it
identifies one retelling inside a family of four, and it leaves the family's common origin
unexamined. Below is the whole family, and three new reclassifications with measurements.

Measurement basis for everything in this section: `features/residue_features.csv`, our own curated
file, read FULL by script; **17,508 missense rows carrying a pLDDT** across **46 genes** (19,578
missense rows total; 2,070 carry no predicted structure). Script:
`C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad\q6_plddt.py`,
run with `python -P`. These are COMPUTED figures over our own data, not observations.

| # | input, as Track 1 uses it | original speaker | how many retellings away | grade | what changes |
|---|---|---|---|---|---|
| 1 | `charge_delta`, `volume_delta_A3`, `hydropathy_delta` | published amino-acid property scales | 1 (a table lookup on ref→alt) | **ADMISSIBLE, but it is a constant, not a measurement** | Track 1 already verified the decisive fact: within each of the 28 observed substitution types these three take exactly one value each. They carry **zero** within-type information. Their chain is clean; their content is nearly empty. |
| 2 | `rsa` (relative solvent accessibility) | the **multiple sequence alignment** behind the AlphaFold model, via the predicted structure | 3 (alignment → predicted model → DSSP-style accessibility → RSA) | **RECLASSIFIED: HEARSAY, admitted only with provenance attached** | see §2.1 |
| 3 | `plddt`, used as the quality gate on #2 and #4 | the same alignment | 2 | **RECLASSIFIED: HEARSAY, and NOT an independent witness to the thing it gates** | see §2.1 — measured ρ = −0.723 against the feature it certifies |
| 4 | predicted `phi` / `psi` | the same alignment | 2 | **HEARSAY with an internal consistency check that passed** | Track 1's own glycine/proline phi test (47.6% vs 0.0% positive phi) authenticates the *column*, not the *structures*. It shows the numbers are self-consistent with the physics AlphaFold was trained toward. A model can be wrong and self-consistent. |
| 5 | `approx_secondary_structure` | #4 | 3 | **HEARSAY (Track 1's own finding, adopted)** | and its name misleads: `approx_strand` is the extended basin including polyproline II. |
| 6 | UniProt `Helix` / `Beta strand` / `Turn` | X-ray and NMR experiments | 1 (a curator transcribing a structure) | **ADMISSIBLE — the business-records exception, and the only independent structural witness we hold** | 6,131 of 19,578 missense rows (31.3%). Agreement with #5: helix 82.7%, strand 77.5%, with **246 experimental beta strands called `approx_helix`**. This is the one place a structural rule can be built on measured rather than predicted structure. |
| 7 | UniProt `Active site` = 0 of 3,537 | curated enzymology | 1 | **ADMISSIBLE, and the zero is a property of the panel** | D-020. The check that the query works is `Binding site` 19 and `Domain` 463 non-zero on the same code path. |
| 8 | `protein_length` | the reference sequence | 1 | **ADMISSIBLE and DANGEROUS** | D-038: every per-gene criterion in this project turned out to be downstream of it (+0.844). It now turns out pLDDT is too — §2.2. |
| 9 | `lfc_mean`, `n_guides` (the labels) | the base-editing screen | 1 | **ADMISSIBLE, one-sided** | D-045: a near-zero LFC is ambiguous between tolerated and never-edited at an editing-failure rate of about a third. The label's *silence* is not evidence of tolerance. |
| 10 | `reference_sequences.json` / `canonical_position` | UniProt release 2026_04 and Ensembl, fetched 2026-12-01 | 1, with a verification | **ADMISSIBLE — the model record of this project** | 3,545 of 3,545 triples match `sequence[position−1] == ref_aa`. That is authentication done right: a wrong frame matches ~5% by chance, a right one 100%, no ambiguous middle. |
| 11 | the 26-reachable-substitution count | the standard genetic code | 1, computed twice | **ADMISSIBLE — two witnesses** | `analysis/codon_reach.py` and Track 1's independent recomputation agree at 26; the BRCA1 SGE file's 149 against the predicted 150 (D-019) is a third, from real data. Different implementations, same answer. |
| 12 | "a canonical table misses **21.4%** of our positions" | **no computation anyone can point to** | — | **RECLASSIFIED: HEARSAY. Withdrawn.** | see §2.3 |

### 2.1 The reclassification that matters: burial and confidence are one witness

The king's prediction was that a physics score computed from a predicted structure is a retelling of
the alignment that built it, and that the pLDDT Track 1 relies on is a property of that same
alignment. I could not test the alignment-depth half without Q2's `n_eff` (it does not exist yet), so
that half remains **PREDICTED, NOT TESTED**, and §5 names the exact test. But the *consequence* the
prediction was aimed at is testable today, and it is worse than the prediction:

> **Spearman(RSA, pLDDT) = −0.723** over 17,508 missense rows with both.
> **Buried fraction (RSA < 0.25): 3.5% of rows at pLDDT < 70 (n = 7,677); 50.5% at pLDDT ≥ 70
> (n = 9,831).** A 14-fold difference across the gate.

Burial and predicted-structure confidence are, in our data, close to two readings of one quantity.
The physical mechanism is real and unmysterious — a well-packed hydrophobic core is both buried and
easy to predict; a disordered loop is both exposed and placed wherever the model likes — but the
custody consequence is immediate and it changes practice:

- **A pLDDT ≥ 70 gate applied to a burial-derived feature is conditioning on the feature itself.**
  It cannot be reported as an independent quality check on that feature. D-020's floor is right as a
  rule about disordered regions and misleading as a validation of `rsa`.
- **D-306's enrichments — buried polar 2.29×, buried bulk 2.15× — are partly statements about where
  AlphaFold is confident.** Nothing here retracts them (they are over 14,059 rows and the mechanism
  is sound), but the right confound list for them now includes "pLDDT band", not only variant type,
  gene, cell line and guide count. That is a new entry on the standing confound list.
- **Track 1's "honest subset" is a different experiment, not a cleaner version of the same one.**
  Which brings us to the second measurement.

### 2.2 The pLDDT gate is a gene selector, and it deselects the genes we can actually score

- **36.8% of the pLDDT variance in our missense rows is between genes** (46 genes, grand mean 69.14).
- **Spearman(per-gene mean pLDDT, protein length) = −0.409** over 46 genes: longer proteins are
  predicted less confidently. So pLDDT carries the protein-length signal that D-038 says every
  per-gene criterion in this project has turned out to be downstream of.
- The gate keeps **9,831 of 17,508 rows (56.2%)**, but it keeps them very unevenly:

| keeps the least | kept | | keeps the most | kept |
|---|---|---|---|---|
| FOXA2 | 13.0% of 415 | | HPRT1, KPNB1, KRAS, POLR1C, PSMA6, RPS20, RNH1 | 100% |
| SOX10 | 17.1% of 385 | | ICAM1 | 96.8% |
| YAP1 | 17.9% of 468 | | EEF2 | 96.7% |
| **BRCA1** | **18.3% of 714** | | NRAS | 93.8% |
| NFE2L2 | 21.3% of 282 | | | |
| ARNT | 24.5% of 612 | | | |
| **PELP1** | **30.0% of 1,302** | | | |
| **HNRNPU** | **36.2% of 480** | | | |

**BRCA1 and HNRNPU are two of the three genes that survive every scoring gate (D-209: BRCA1, HNRNPU,
MED12), and the pLDDT floor removes 82% and 64% of their rows.** NFE2L2 is one of the five that pass
both gates in D-034, and it loses 79%. A structural skill gated at pLDDT ≥ 70 is therefore evaluated
on a gene mixture shifted away from exactly the genes whose labels are reproducible. That is a
selection artefact of the same shape as the nine already retracted, and it is invisible in a pooled
number. **Every pLDDT-gated score must be reported with its surviving row count per gene beside it**,
and the floor must be swept rather than chosen (Track 1 already says this; this is the measurement of
why).

### 2.3 Our own number, reclassified as hearsay

"A precomputed table keyed to a canonical transcript misses 21.4% of our positions" appears in the
Track 2 king's plan §7 and in this queen's own task brief. **It traces to no computation I can
reproduce.** Four measures over `features/residue_features.csv` give 18.83% (distinct positions),
19.19% (missense positions), 19.21% (all rows) and 19.61% (missense rows). None is 21.4%.

And the verb is wrong in a way that matters more than the digit: a canonical-keyed table mostly does
not *miss* these positions, it returns **a different residue's score**. Measured from the
`canonical_position` column: **421 of 3,545 positions (11.88%) are silently shifted** (BRCA1 −21 on
42 positions, HNRNPU +19 on 47, NF1 +21 on 128 **after the exon-23a site only**, PELP1 −50 on 204),
and **14 (0.39%) have no canonical counterpart at all**. Total exposure 435 of 3,545 = **12.27%**;
zero shifted positions in the other 43 genes. Full table: `Q6-isoform_join_risk.csv`.

This is the house rule against citing our own reports, caught inside a single working day: a figure
moved from one of our documents into another and then into a task brief, and arrived at a queen as a
premise. **Status: withdrawn and replaced by the table above.** How it should have been written the
first time: "18.8% of positions by distinct (gene, position, ref) triple over 3,552, of which 12.3%
would be mis-joined or absent under a bare-position canonical join."

---

## 3. The same audit turned on Track 2's own inputs

A lens applied only outward is a weapon. These are ours.

| # | Track 2 input | original speaker | grade | what it may not be used for |
|---|---|---|---|---|
| T1 | a conservation score from an MSA (Q2/Q3, the headline skill) | homologue sequences in UniRef/Ensembl Compara | **ADMISSIBLE, but NOT independent of Track 1's structural features at the chain level** — both descend from homologue alignments of the same proteins, and an AlphaFold model is built from such an alignment | it may **not** be reported as "evolution agrees with physics." Agreement between a conservation score and a burial score is the suspect case, not the reassuring one. The disagreement cells are the informative ones (king's plan §9). |
| T2 | `n_eff` (alignment depth) travelling with every score | the same alignment | **ADMISSIBLE and REQUIRED** | it is the exposure field. A conservation score without it will eventually report a zero and mean it. |
| T3 | the collaborator's ESM-2 ablation (−0.055, −0.016) | hoang/knowledge-harness, reached through `DECISIONS.md` D-053 | **SECONDHAND. Admitted for direction within their own evaluator only** | it may **not** be used as proof that our conservation feature will lose. Their metric's comparability with ours is the **top unblocked item in `BACKLOG.md`** and is unsettled; their evaluator was not read in this unit. |
| T4 | the +0.441 pooled ceiling (D-030) | two sessions, **different implementations** (+0.441 and +0.462) | **ADMISSIBLE — the project's model of corroboration, and the standard this file is measured against** | but see §3.1: independence is per-quantity, not per-session. |
| T5 | the admissibility criterion itself | Brandes et al. 2023, `Results`, read PART: "we only considered methods that (1) were not trained on clinical databases such as ClinVar and HGMD or used features from methods trained on such data" | **ADMISSIBLE as external corroboration of the RULE** | it does **not** corroborate our per-candidate verdicts (their list of 19 is in a supplementary table, NOT-OPENED), and their criterion (2) — no allele frequency — is stricter than ours is required to be, because our benchmark is a fitness screen, not ClinVar. |
| T6 | "AlphaMissense was trained on population frequency" | **nobody I opened** | **INADMISSIBLE: the field's common belief, i.e. hearsay with no identifiable speaker** | nothing. The cell stays blank until the Science methods are read. |
| T7 | every licence in the census | the record the bytes come from | **ADMISSIBLE only when read at the artifact** | a README's licence statement may not be carried onto a file: the same AlphaMissense files sit under two Zenodo records with `cc-by-4.0` and `cc-by-nc-sa-4.0` respectively (`Q6-predictor_census.md` §3). |
| T8 | Q1's probe records (`C:\Temp\ffff-track2\probe-records\tables.json`) | an HTTP HEAD at a stated UTC time, with the resource-guard line before and after | **ADMISSIBLE — the business-records exception satisfied** | see §4. |

### 3.1 A refinement to our own rule about corroboration

D-034's rule is "two agreeing estimates built the same way are one estimate." The same two sessions
produced both of these:

- the **pooled** ceiling: +0.441 and +0.462 by different implementations → genuinely two witnesses,
  and it survived everything;
- the **per-gene** reliability tables: identical sixfold pair-inflation error → one witness, and it
  put CUL3 and POLR1C into a recommendation that had to be retracted.

So independence is a property **of the quantity, not of the pair of analysts**. The right question is
never "did two people agree?" but "which input did each one's number pass through, and were those
inputs the same?" Two sessions can be independent on one quantity and a single witness on the next
one, in the same afternoon, using the same scripts.

---

## 4. What a record that is admissible despite being second-hand looks like

Q1's probe did not resolve a single licence, and it is nevertheless the best-documented input in this
track. Its row for AlphaMissense reads:

> `"licence_claim_unverified": "CC-BY-4.0 with a non-clinical-use note; CONFIRM on the Zenodo record"`

and the file carries `"method": "HTTP HEAD (and one GET of the record page where it is small). No
table was downloaded. Size and reachability only."`, the UTC start time, the free space on C: at
probe time, and the resource-guard line before and after.

That is the business-records exception in full: made at the time, in the regular course of the work,
by a process with a duty to record accurately, **with its provenance attached and its own limits
stated**. The unverified claim is *labelled* unverified, so it could not be mistaken for a finding —
and when I confirmed it (§3, T7), the answer turned out to be "it depends which Zenodo record", which
a less careful note would have buried. **Compare entry #12 above**: a number with no provenance
attached travelled three documents in a day and arrived as a premise. Same project, same week. The
difference is not care or intelligence; it is whether the provenance travelled in the same field as
the value.

---

## 5. What this audit CANNOT say

1. **It did not test the king's alignment-depth prediction.** Whether pLDDT is a property of
   alignment depth is **untested here**, because Q2's `n_eff` does not exist yet. What I measured is
   the consequence the prediction pointed at (burial ↔ confidence, ρ = −0.723), not the mechanism.
   **The exact test, for whoever has Q2's output:** per position in the 17,508 rows, Spearman
   (pLDDT, n_eff) pooled and per gene, with n per gene; then the partial correlation of RSA with
   pLDDT holding n_eff fixed. If the pooled ρ(pLDDT, n_eff) exceeds about 0.4 with consistent sign
   across genes, the prediction is confirmed and conservation and pLDDT must never be used as
   independent fields. If it is near zero per gene while large pooled, it is a between-gene effect —
   which, given §2.2, is what I would bet on, and which is a *different* finding with the same
   practical consequence.
2. **ρ = −0.723 is a correlation over rows, not a causal claim, and it is not a per-gene result.**
   36.8% of pLDDT variance is between genes, so part of that correlation is gene composition. I did
   not compute it within gene. **A within-gene version could be much weaker**, and nothing in §2.1
   should be quoted without this sentence.
3. **"Hearsay" here is not a verdict on correctness.** `rsa` is reclassified as a retelling; it may
   be perfectly accurate. The grade constrains what the number can be used to *prove* — above all
   that it may not be counted as a second, independent witness beside another quantity from the same
   alignment.
4. **The audit is one level deep for most inputs.** I traced CADD two levels (to PolyPhen's UniProt
   labels). I did not trace PROVEAN or FATHMM inside REVEL, or anything inside MPC. An input can be
   hearsay through a hop I never looked at.
5. **It cannot say that any of this improves a score.** No MCC was computed in this unit. A perfectly
   authenticated input can be useless, and §2 item 1 is exactly that case: three features with a
   clean chain and no within-type information.
6. **The 27% identifier failure rate is my own, measured on 11 attempts (3 of 11).** It is a wide interval and
   it says nothing about anyone else's pipeline. It is reported because the direction is what matters:
   above zero, and silent.
7. **Nothing here was run against `ffff-proto5`, and its `private/` was not read.** Every number in
   this file comes from `features/residue_features.csv`, `DECISIONS.md`, fetched public records, and
   Q1's probe output. What that does **not** cover: it does not establish that `features/` itself is
   free of the test box's content — I did not audit that, and this check does not look at it.
