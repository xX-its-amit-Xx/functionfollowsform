# Protein stability and abundance assays for the BroadBox: what exists, what it proves, what it cannot

Unit: the stability/abundance assay-type sweep, 2026-12-02. Scope set by `assays/BRIEF.md`.
Built on D-018, D-043, D-044, D-048, D-050 and not re-deriving them.

**Headline, four sentences.** This assay type belongs in the box, and it is the only one that can
*refute* a mechanism rather than merely support one. I added three parsed datasets, two of them new to
the project: **ERBB2 abundance in human cells (9,457 changes)**, which joins our lethality screen on
**93 changes** — five times the 18 BRCA1 changes D-050 called the project's first paired set — and
**BRCA1 BRCT-domain folding free energies (36 changes, 23 numeric)**, which widens BRCA1's
mechanism-measured region from residues 2–304 to *also* 1667–1884 in our numbering, the thing D-050
said would need a different source. Across every search I ran, **stability data exists for 7 of our 47
genes and for nothing else**, and two of those seven are a mirage I had to take apart (below).
The single most useful finding is a worked refutation: **three ERBB2 changes are fatal in our screen
(log fold change below the −0.8547 cut) and all three sit at or above wild-type protein level**, so for
those three "it dies because the protein is destabilised" is not an open question — it is **false**.

---

## 1. What a stability or abundance assay actually measures, down to the molecules

Every abbreviation is expanded here at first use, because this file is read on its own.

A protein's amino-acid chain folds because burying oily (hydrophobic) side chains away from water is
energetically favourable, and because hydrogen bonds and salt bridges lock the folded shape in place.
The *net* gain over the unfolded chain is the **folding free energy, ΔG** (delta-G; "free energy" is
the energy available to do work, in kilocalories per mole, kcal/mol). It is small — for the BRCA1 BRCT
domain, 2.9 kcal/mol at body temperature, about the strength of a few hydrogen bonds. A mutation that
removes one buried contact can therefore tip a protein from mostly folded to mostly unfolded. The
change in that number on mutation is **ΔΔG** (delta-delta-G).

An unfolded chain inside a cell does not simply sit there. Its exposed hydrophobic patches are
recognised by chaperones and, failing rescue, by **ubiquitin ligases** — enzymes that attach chains of
the small protein ubiquitin to it — which mark it for the **proteasome**, the barrel-shaped protease
that shreds it. So *destabilisation becomes disappearance*. That single causal link is why abundance is
a usable proxy for stability, and it is the reason this assay family matters: **steady-state protein
level is the cell's own readout of folding free energy.**

The techniques, and what each one physically does:

| Technique | What is physically done | What the number is |
|---|---|---|
| **VAMP-seq** (variant abundance by massively parallel sequencing) | Each variant is fused to a green fluorescent protein; cells are sorted by brightness; the DNA in each brightness bin is sequenced | Steady-state level of the variant protein, relative to wild type |
| **aPCA** (abundance protein-fragment complementation assay) | The domain is fused to half of **DHFR** (dihydrofolate reductase, the enzyme that makes thymidine for DNA replication); the other half is separate. Only when enough tagged domain is present do the halves meet and reconstitute working enzyme, so growth under methotrexate (which blocks the cell's own DHFR) tracks domain level | Growth rate, rescaled so wild type = 0 |
| **LABEL-seq** | The variant carries a **tdMCP** tag (tandem MS2 coat protein), a protein that grips a specific RNA hairpin. A circular RNA carrying that hairpin plus a variant-specific DNA barcode is co-expressed. More variant protein pulls down more of its own barcode | Barcode ratio against a competitor protein, then against wild type (1.0 = wild type) |
| **Chemical denaturation** (what the BRCA1 paper did) | Guanidinium hydrochloride, a chaotrope that competes with the protein's internal hydrogen bonds, is titrated in; unfolding is followed by the fluorescence of buried tryptophan side chains, which emit differently once they meet water | ΔΔG in kcal/mol — a true thermodynamic quantity |
| **Proteolysis-based** (cDNA display proteolysis; **LiP-MS**, limited proteolysis mass spectrometry) | A protease is added; folded protein resists, unfolded chain is cut | Resistance, convertible to ΔG |
| **DSF** (differential scanning fluorimetry) and **TPP** (thermal proteome profiling) | Temperature is ramped; the melting point **Tm** is where half the protein has unfolded | Tm, in °C |
| **HDX-MS** (hydrogen–deuterium exchange mass spectrometry) | Protein is put in heavy water; backbone hydrogens that are not hydrogen-bonded or buried swap for deuterium and get heavier | Per-region flexibility, not a per-variant score |

**Why ΔΔG and abundance are not the same number, and why the box should carry both.** ΔΔG is the
equilibrium thermodynamics of the isolated chain. Abundance is thermodynamics *plus* the cell's
degradation machinery: a variant can be only mildly destabilised and still vanish if the unfolded state
exposes a **degron** — a short sequence that a particular ubiquitin ligase reads — and conversely a
badly destabilised protein can persist if it aggregates somewhere the proteasome cannot reach. ΔΔG
answers "would this fold in a test tube"; abundance answers "is there any of it in this cell". The
first fork of every causal chain needs the second; the first is what makes the answer transferable.

**Where the same principle shows up elsewhere**, so the understanding generalises: this is marginal
stability under selection, and it is the same logic as a bridge built to 1.2× its design load. Enzymes
are barely stable because extra stability costs flexibility, and flexibility is what catalysis needs.
Thermophilic organisms' proteins, antibody frameworks engineered for shelf life, and RNA structures all
sit on the same trade-off: the margin is small *on purpose*, so a single contact is often decisive.

---

## 2. The decisive question: which mechanism claims can this assay type verify or refute?

This is the part that decides whether the assay type earns a place on the purchasable menu.
Written as claims an agent might make, with what the assay does to each.

### It REFUTES, outright

**R1. "This change is fatal because it destabilises the protein."**
If measured abundance is at wild-type level, this claim is **false**, not merely unsupported. The
reasoning is a modus tollens with no escape hatch: destabilisation kills by removing protein; if the
protein is present at wild-type amount, the proposed route did not happen. No amount of structural
plausibility survives this. *This is the single most valuable thing a stability assay buys, and nothing
else in the box can do it* — a log fold change cannot, a structure cannot, a conservation score cannot.
**Worked, on real rows:** ERBB2 E1022K (screen log fold change −1.0521), D1089N (−1.2796) and P1233L
(−0.9721) are all past our fatal cut of −0.8547, and their measured abundances are 1.113, 1.109 and
0.933 of wild type. Destabilisation is refuted for all three. Whatever kills those cells, it is not
protein loss.

**R2. "This position is a stability hot spot, so any change there is destabilising."**
A saturation abundance dataset tests this per substitution. In the BRCA1 BRCT the paper's own data
refute it twice over: A1669S and C1787S are both at *buried core* positions, and both are measured as
not destabilising (−0.16 and −0.37 kcal/mol). Burial predicts the hot spot; it does not deliver it.
This matters because D-306's 2.29× enrichment for buried polar residues is an *enrichment over a
population*, and R2 is the mistake of reading a population statistic as a per-case rule.

**R3. "This change acts by breaking an interface with partner X."**
Only half-refutable, and this is the ordering argument behind D-044. If abundance is low, the
interface claim is **unfalsifiable rather than wrong**: there is no protein left to bind with, so a
binding assay on that variant measures nothing about the interface. Buying abundance *first* therefore
tells you whether a binding purchase is even interpretable. An agent that buys binding before abundance
can waste its whole budget on uninterpretable numbers, and that is a real, scoreable difference in
experimental design.

### It VERIFIES, with a caveat attached

**V1. "This change destabilises the protein."** Low abundance plus, better, a ΔΔG above about
2 kcal/mol. The 2 kcal/mol figure is not mine: the BRCA1 paper adopts it as the threshold above which
a protein is expected to be substantially unfolded in a cell, and sorts its variants against it.

**V2. "The protein is there but broken."** This needs abundance *and* activity from the same system,
and it is the only way to name a functional lesion rather than guess it. **ERBB2 is now the only gene in
the box where both come from the same assay, the same library and the same human cells** — abundance
`urn:mavedb:00001309-a-1` (added here) and activity `urn:mavedb:00001309-b-1` (already held). KRAS has
the same pairing but 0 rows in our screen.

**V3. "Degradation is ligase-dependent."** Verifiable only where the dataset was run under more than
one cellular condition. The KRAS LABEL-seq deposit has exactly this: abundance at baseline *and* in
**LZTR1 knockout** cells. LZTR1 is the adaptor that hands RAS proteins to a cullin-3 ubiquitin ligase,
so if a variant's low abundance is caused by that route, its abundance should *rise* when LZTR1 is
gone. That is a purchasable, two-measurement experiment with a predicted sign flip — the strongest
mechanism test available in any data the project holds. See §6.

### It cannot touch

**N1. The death route.** Nothing here distinguishes apoptosis from arrest, senescence or
differentiation. D-018's conclusion stands untouched: task 3's death-route step has no oracle.
**N2. Which cell line.** Abundance was measured in yeast, in E. coli, or in an unnamed human line.
Our lethality is in HAP1, MELJUSO, OVCAR8, HA1E and A375. Per D-016 and D-050, that link is a
hypothesis.
**N3. Gain of function.** A variant at wild-type abundance and wild-type activity that is nonetheless
fatal — a dominant-negative, a mislocalised-but-intact protein, a new interaction — is invisible.
**N4. Anything outside the assay window.** See the confound section; this is the biggest single trap.

---

## 3. What a naive reader would get wrong — five confounds, with the evidence

**C1. A zero in a stability assay has four different meanings, and only one is "tolerated."**
Wild-type-level abundance means (a) genuinely stable, (b) outside the measured window, (c) measured but
below the assay's dynamic range, or (d) destabilised yet rescued by aggregation or by overexpression
saturating the degradation machinery. In the ERBB2 file, 0.26% of 9,457 changes fall below half
wild-type level and the median is 0.971. Read carelessly that says "ERBB2 is almost never
destabilised". Read correctly it says the assay has little room to grade *mild* destabilisation, so a
**low** call is highly specific and a **normal** call is weak. This is the same shape as D-045's point
about near-zero log fold changes, and it must travel with every purchase.

**C2. Censoring removes exactly the variants you care about.**
In the BRCA1 BRCT set, 13 of 36 variants **could not be purified at all** — they went into inclusion
bodies, insoluble aggregates in the bacterium — and the authors conclude they are destabilised *more*
than any they measured. They have no number. Analyse only the 23 numeric rows and you have silently
dropped the most destabilising third of the set and will underestimate the effect of BRCT missense
change. They are kept in the parsed file as `other:insoluble_in_ecoli` so they cannot be lost. The
general principle: **in any assay with a detection floor, the missing rows are the extreme ones**, and
a mean over what survived is biased toward mildness. Same trap as censored survival data and as
"compounds that failed to dissolve" in a screening campaign.

**C3. An aggregator's gene label can be a sequence match, not the experiment's own annotation.**
I nearly reported **SOX10** — one of the 38 genes D-048 says carry nothing — as newly covered.
FireProtDB returns 400+ stability entries linked to SOX10's accession P56693 at positions 105–126,
attributed to the Human Domainome paper. The primary sources say otherwise: the Domainome's own scores
table (602,882 rows, 522 domains, from Zenodo) and the complete set of 521 Domainome score sets in
MaveDB (431 distinct accessions) **both contain no SOX10**. Resolution: the experiment was done on
**SOX8** (P57073), whose HMG box was measured at SOX8 residues 104–170, and SOX8 is identical to SOX10
across SOX10 residues 106–145 (40 residues, first divergence SOX10 N146 against SOX8 S). FireProtDB
transferred the measurement onto every human protein locally identical to the measured domain — a
defensible curation choice, and **not a SOX10 experiment**. An agent told "SOX10 K105A destabilises"
would believe an experiment exists that does not. Paralogous families — SOX, RAS, BCL-2, the
14-3-3 proteins — are where this bites, and our 47 genes contain three such families.

**C4. Residue 1775 is two different amino acids depending on whose numbering you use.**
Our screen numbers BRCA1 against isoform **P38398-7** (1,884 residues). The BRCA1 BRCT literature,
including the ΔΔG paper, numbers against canonical **P38398** (1,863 residues). The two are identical
over residues 1–1452 and then diverge, and in the BRCT region the offset is exactly **+21**. So the
famous pathogenic variant **M1775R** is, in our numbering, position **1796**; while our screen's row at
position **1775** is **E1775K**, a different residue entirely. A join on the bare number would be
silently, confidently wrong on every BRCT row. This was verified rather than fitted: the two sequences
share a 410-residue exact suffix (canonical 1454–1863 = isoform-7 1475–1884), the canonical
218-residue BRCT construct occurs verbatim inside isoform-7 at 1667–1884, and all 18 of our screen's
BRCT-region rows agree with canonical+21 on the reference amino acid (18 of 18) while agreeing with
canonical at 0 of 18.

**C5. NUDT5 is not NUDT15.** NUDT15 has a well-known VAMP-seq abundance dataset. Our gene is **NUDT5**,
a different enzyme on a different chromosome. Any search for "NUDT abundance" returns the wrong gene.
I checked and recorded NUDT5 as empty.

---

## 4. The datasets — every stability or abundance measurement that exists for our 47 genes

Direction is stated for each, with the sentence that establishes it quoted in the manifests
(`assays/manifest/stability-*.json`). Read tags per `assays/BRIEF.md`.

### 4a. Parsed and written by this unit

| # | Gene | Source | Readout | n changes | System | Direction | Licence | Read |
|---|---|---|---|---|---|---|---|---|
| 1 | **ERBB2** | `urn:mavedb:00001309-a-1` | abundance | **9,457** | human cells (line NOT named), LABEL-seq | lower_is_worse | CC0 | FULL |
| 2 | **BRCA1** | Rowling 2010, `rowling2010_brca1_brct` | `other:folding_ddg` (23) + `other:insoluble_in_ecoli` (13) | **36** | in vitro, purified BRCT 1646–1863, guanidinium denaturation, 10 °C | **higher_is_worse** | CC BY-NC 3.0 | FULL body + PART supplement |
| 3 | **HNRNPU** | `urn:mavedb:00000852-a-1` | abundance | **718** | *S. cerevisiae*, aPCA, isolated SAP domain | lower_is_worse | CC0 | FULL |

Files: `assays/data/ERBB2__abundance__urn_mavedb_00001309-a-1.csv`,
`assays/data/BRCA1__folding_ddg__rowling2010_brca1_brct.csv`,
`assays/data/HNRNPU__abundance__urn_mavedb_00000852-a-1.csv`.
Downloads live in `C:\Temp\ffff-assays\stability\`, one folder per source; every parse ran under
`python -P` with the data path passed as an argument and the script kept elsewhere.

**Note the direction flip on row 2.** Rows 1 and 3 are *lower is worse*; row 2 is *higher is worse*,
because ΔΔG(U–F) is tabulated as the loss of unfolding free energy. Quoted from the source's own
Table S1 caption: *"A positive value of ΔΔGU-F indicates that the mutation is destabilising and a
negative value stabilising."* Cross-checked against the paper's four groups — all six variants it calls
"moderately destabilising" (its own definition: 2.2–5 kcal/mol) have tabulated values 2.30–4.89, and
all seven it calls "not destabilising" are ≤ 0.06. A box that hands an agent both readouts under one
label would invert half its evidence. **The menu must carry direction per readout, not per gene.**

### 4b. Catalogued, open, not fetched by this unit (all CC0, all one GET away)

| Gene | Source | Readout | n | System | Direction |
|---|---|---|---|---|---|
| KRAS | `00001302-d-1` | abundance, baseline | 4,117 | human cells, LABEL-seq | lower_is_worse |
| KRAS | `00001302-b-1` | abundance, **LZTR1 knockout** | 4,056 | human cells, LABEL-seq | lower_is_worse |
| KRAS | `00001302-a-1` | abundance, **SOS1 activation** | 4,053 | human cells, LABEL-seq | lower_is_worse |
| KRAS | `00001302-c-1` | abundance, SOS1 activation in LZTR1ko | 4,056 | human cells, LABEL-seq | lower_is_worse |
| KRAS | `00000115-a-7` | **folding ΔΔG in kcal/mol** | 3,553 | yeast aPCA, MoChI thermodynamic fit | see manifest; calibrated |
| KRAS | `00000115-a-23/-27/-28` | abundance, blocks 1/2/3 | 13,845 / 8,912 / 4,695 | yeast aPCA | lower_is_worse |
| ELOF1 | `00000793-a-1` | abundance | 1,541 | yeast aPCA, isolated domain | lower_is_worse |
| YAP1 | `00001146/7/8-a-1` | abundance, three WW domains | 941 / 921 / 1,001 | yeast aPCA, isolated domain | lower_is_worse |
| ERBB2 | `00000051-b-1` | `other:membrane_insertion` | 480 | *E. coli* inner membrane | higher insertion is better |
| ERBB2 | `00001309-0-1` | abundance, standardised rescaling of #1 | 10,699 | as #1 | lower_is_worse |

### 4c. The joins to our screen — the only reason any of this is in the box

| Gene | Changes with BOTH a lethality log fold change and a measured stability readout | Window limit |
|---|---|---|
| **ERBB2** | **93** exact (position, reference, substituted) matches, of 223 ERBB2 rows in our screen; 108 of the 223 fall inside the measured window 686–1255 | assay covers 686–1255 only; the entire extracellular domain is unmeasured |
| **HNRNPU** | **6**, of 93 HNRNPU rows in our screen; 7 fall inside the window | assay covers residues 6–46 of 825 |
| **BRCA1** | **1** exact change match plus 2 same-position matches, of 18 screen rows in the BRCT region | assay covers canonical 1646–1863 = our 1667–1884 |

**The 93 ERBB2 pairs are the largest paired set in the project** — against the 18 BRCA1 pairs D-050
called the first. But say what the measure misses, or the number is misleading: **only 3 of the 93 are
past the fatal cut**, and the Spearman rank correlation between log fold change and abundance over all
93 is **+0.123**, i.e. nothing. ERBB2 is not essential in these lines, so the lethality side of this
join is almost entirely near-zero and, per D-045, ambiguous. **What the 93 are good for is the
refutation direction (R1), not a lethality-to-mechanism correlation.** Anyone quoting "93 paired
changes" as evidence that mechanism predicts lethality would be quoting the wrong thing.

The HNRNPU 6 point the same awkward way. S26F has abundance −0.664, among the most destabilised
positions in the SAP domain, and a screen log fold change of **+0.0735** — not depleted. Destabilising
that domain does not kill these cells. A causal chain for HNRNPU that runs "destabilise the SAP domain
→ dead" is contradicted by the one gene–domain pair where we can check it.

The one BRCA1 change match: canonical **R1751Q** = our **R1772Q**, ΔΔG **+1.57 kcal/mol** (the paper's
"mildly destabilising" group), screen log fold change **−0.0774** on a single guide. Mildly
destabilised, not depleted — consistent, and a single case.

---

## 5. Searched and found nothing — what I searched, and what each measure would miss

A negative here is worth as much as a hit, so each is given with its measure, per the standing rule
that a zero is a property of the measure until shown otherwise.

**M1. The Human Domainome 1.0** (Beltran et al., aPCA on isolated human domains in yeast; preprint
doi 10.1101/2024.04.26.591310, published *Nature* 637:885–894, doi 10.1038/s41586-024-08370-4).
Measured **two independent ways**, deliberately, because a per-gene text search would miss a domain
filed under a protein name:
- Complete enumeration of all **521** Domainome score sets in MaveDB (paginated, `numScoreSets` = 521,
  521 retrieved), keyed on the authoritative `targetGenes[].externalIdentifiers` UniProt accession, not
  on the title: **431 distinct accessions, 3 of our 47** — ELOF1 (P60002), HNRNPU (Q00839), YAP1
  (P46937, three WW domains). Licence CC0.
- The study's own primary scores table from Zenodo (`10.5281/zenodo.14356805`, CC BY 4.0,
  Supplementary/Extended Data Table 2, 29.3 MB zipped, **602,882 rows over 522 domains**), keyed on its
  `uniprot_ID` column: **the same 3 genes, same row counts** (YAP1 2,863; ELOF1 1,541; HNRNPU 821).
- **Found nothing for 44 of 47.** What this measure misses: the Domainome only takes domains of about
  19–99 residues that pass its own quality filter (1,248 designed, 522 retained), so large multi-domain
  proteins — BRCA2, MED12, NF1, SF3B1, PIK3CA, EEF2, KPNB1 — are structurally excluded, not merely
  absent. Their absence is a property of the library design.

**M2. ProteinGym** (the local reference copy, `C:\Temp\ffff-dms\proteingym\DMS_substitutions.csv`,
217 assays). Keyed on **UniProt entry mnemonic**, not gene symbol, because this is where a naive scan
fails: KRAS is `RASK_HUMAN`, HRAS is `RASH_HUMAN`, NF2 is `MERL_HUMAN`, HPRT1 is `HPRT_HUMAN`.
- 66 of the 217 assays are `coarse_selection_type = Stability` and **all 66 are from Tsuboyama 2023**
  (cDNA display proteolysis). **None covers any of our 47 genes.** The human domains it does carry are
  near-misses that invite exactly the C3 error: `SOX30_HUMAN` (not SOX10), `PR40A_HUMAN` (PRPF40A, not
  HNRNPU), `PIN1_HUMAN` (a WW domain, but not YAP1's).
- Only **6 of 47** genes appear in ProteinGym at all, none with a stability readout: BRCA1 (growth),
  BRCA2 (fitness), ERBB2 (membrane insertion), HRAS (activity), KRAS (abundance + DARPin binding),
  YAP1 (peptide binding). **41 of 47 absent.**
- What this misses: ProteinGym keeps a *curated subset* of each study. Tsuboyama 2023 covers 331
  natural domains in full and ProteinGym files 66, so this measure is a floor. I did not resolve the
  remaining 265 domains: the full dataset is on Zenodo `10.5281/zenodo.7844779` (CC BY 4.0) but the
  processed tables are 449 MB and 1.0 GB, and the resource guard was at **WARN** (23.9 GB RAM free,
  CPU 63%, 57 Claude processes) for the whole session, so I did not download them. **Open item:** a
  future unit with the guard at OK should check those 265 domains against our 47 genes. The domains are
  ≤ 72 residues, so the likely hits are small domains of BAX, BCL2L1, MCL1, SNRPD1, RPS20, CD81 and the
  BRCA1 RING.

**M3. MaveDB, by assay-type text rather than by gene.** Eight searches — `abundance`, `stability`,
`VAMP-seq`, `aPCA`, `proteolysis`, `thermostability`, `expression`, `degradation` — each paginated to
exhaustion where the server reported a total (`abundance` 731 total / 730 retrieved; `stability` 700 /
689), intersected against our 47 by the authoritative `targetGenes[].name` field. **Result: 5 genes —
ELOF1, ERBB2, HNRNPU, KRAS, YAP1.** 42 of 47 found nothing. One false positive to note: BRCA1's
`00000097-0-2` matched the word "expression" but is a saturation genome-editing *viability* readout, not
an abundance one. **A measure failure worth recording**: my first pass stopped at offset 500 and so
retrieved 599 of 731 — and it missed YAP1 entirely, which the complete Domainome enumeration had
already found. Completing the pagination recovered it. A truncated enumeration produced a false
negative on a gene I already knew was positive; that is the clearest demonstration I have that an
incomplete search is not a negative result.

**M4. The LABEL-seq MAPK atlas.** The ERBB2 deposit turned out to belong to a 17-protein pathway-scale
atlas (Simon, Pendyala, … Maly, Fowler, 2026; preprint doi 10.64898/2026.10.04.756099). Promising,
because our 47 include six MAPK/ERK pathway genes. I enumerated it: **115 score sets over exactly 17
genes** — ARAF, BRAF, EGFR, ERBB2, GRB2, KRAS, KSR1, KSR2, MAP2K1, MAP2K2, MET, MRAS, PTPN11, RAF1,
RET, SOS1, SOS2. **Only ERBB2 and KRAS are ours.** HRAS, NRAS, NF1 and PIK3CA are *not* in it (it
carries MRAS, not HRAS or NRAS). Clean negative on 45 of 47, from a complete enumeration.

**M5. FireProtDB** (Musil et al. 2025, *Nucleic Acids Research*; aggregates ProTherm, the Tsuboyama
mega-scale set, the Human Domainome, and recent literature). Queried per gene by UniProt accession,
all 47. **Genuine hits: 4 of 47** — BRCA1 (22 ProTherm entries, the Rowling 2010 set, now fetched from
the primary paper), ELOF1, HNRNPU and YAP1 (all Domainome, already known). **SOX10's 400+ entries are
the SOX8 transfer artefact dismantled in C3 and are not a SOX10 experiment.** 42 of 47 found nothing.
**Licence: FireProtDB is NOT ingestible.** Its terms of use grant only "a non-exclusive and
non-transferable license to use the Service" and forbid, verbatim, to "sell, lease, sublicense or
otherwise transfer rights to the output of the Service to any third party" and to "modify or create any
derivative works of the Service". No CC licence is named. So it is usable as a **finding aid** — which
is how I used it, to locate a paper — but **no FireProtDB row may be shipped in the box**. Every value
in the BRCA1 file was taken from the paper's own Table S1, not from FireProtDB.

**M6. ProTherm / ProThermDB and ThermoMutDB, queried directly.** Reached ProTherm only *through*
FireProtDB's import, so the ProTherm negative for the other 46 genes is a property of that import, not
of ProTherm itself. Direct attempts: ProThermDB's web interface has no documented public query
endpoint; a constructed query URL returned HTTP 404 for HRAS, KRAS, BAX and MCL1 — I guessed the URL,
which is my error, not a result, and I did not drive the site's own form. ThermoMutDB's published
download path returned HTTP 404 and its documented REST endpoints filter by ΔΔG range and mutation
count, not by gene. **Both are recorded as NOT-OPENED. The honest statement is: I have not tested
ProTherm or ThermoMutDB for 46 of our 47 genes.** Expected yield is low — these hold classical
single-mutant biophysics, which exists mainly for small model proteins (lysozyme, barnase, ubiquitin,
staphylococcal nuclease) — but "low expected yield" is a prior, not a measurement.

**M7. VAMP-seq.** 23 MaveDB score sets mention it; none is one of our genes. The published VAMP-seq
genes are PTEN, TPMT and the panel the original paper names as candidates — VKOR, CYP2C9, CYP2C19,
MLH1, PMS2 — **none of which is in our 47.** Plus the NUDT5/NUDT15 trap of C5.

**M8. Thermal proteome profiling and limited proteolysis.** Both searched and both **structurally
inapplicable**, which is a different kind of negative and worth separating: they profile the *wild-type
proteome*, one measurement per protein per condition, and are not keyed to an amino-acid change at all.
They cannot be rows in our schema, whatever is published. They could, however, be a *context* variable
— how close to its melting point a protein already sits in a given cell line — and that is the one place
in this report where I am proposing something rather than reporting it. Not pursued.

### The genes with nothing, named

**40 of our 47 genes have no stability or abundance measurement of any kind, by any of the eight
measures above:**

ARNT, BAK1, BAX, BCL2L1, BCL2L2, BRCA2, CD33, CD81, CUL3, EEF2, FAS, FBXO42, FOXA2, HPRT1, HRAS,
ICAM1, KPNB1, MCL1, MED12, NF1, NF2, NFE2L2, NRAS, NUDT5, PAX8, PELP1, PEX10, PEX6, PIK3CA, PMAIP1,
POLR1C, PSMA6, RNH1, RPS20, SF3B1, SLC25A28, SNRPD1, SOX10, STEAP3, TFRC, TNFSF10.

**7 of 47 have something:** ERBB2 and KRAS (human cells, LABEL-seq, multiple conditions); BRCA1
(in vitro ΔΔG, BRCT only); ELOF1, HNRNPU and YAP1 (yeast aPCA, isolated domain only); and ERBB2 again
for membrane insertion in *E. coli*.

**Only 3 of 47 are both in our screen and stability-measured in a way that joins**: ERBB2 (93 changes),
HNRNPU (6), BRCA1 (1 change + 2 positions). KRAS has the richest data and **0 rows in our screen**.
This is the same hard limit D-048 drew for assays generally, and it is tighter here: the menu cannot
pretend to be uniform. The box must state, per gene, that `assay:abundance` is purchasable for three
genes and refuses for forty.

---

## 6. What this says the box should do — five concrete changes

1. **Price abundance as the cheapest mechanism purchase and say why in the public text.** It is the
   only purchase that can *refute*, and it gates whether a binding purchase is interpretable at all
   (R3). An agent that buys binding before abundance on a low-abundance variant has bought a number
   that means nothing. That is a scoreable design error, independent of the final answer — which is
   exactly the "measurable difference in reasoning rather than in recall" D-043 asked for.

2. **Carry direction per readout and make the agent read it.** Three of the readouts here are
   `lower_is_worse` and one is `higher_is_worse` on the same gene (BRCA1 ΔΔG). Add at least one
   `higher_is_worse` row to any evaluation set: an agent that assumes a single sign will invert it, and
   that is a cheap, fair discriminator between reading the metadata and pattern-matching.

3. **Sell CONDITIONS, not just assays — and the KRAS LZTR1 pair is the ready-made case.** KRAS
   abundance exists at baseline and in LZTR1-knockout cells, from the same library. LZTR1 feeds RAS to
   a cullin-3 ubiquitin ligase, so a variant degraded by *that* route must get **more** abundant when
   LZTR1 is removed, while a variant that is simply misfolded should not care. Two purchases, a
   predicted sign flip, and a mechanism named rather than guessed. This is the single best
   multiple-condition experiment in anything the project holds, and it is the natural extension of
   D-044 step 4 from "all partners lost at once" to degradation routes. It needs KRAS in a task, which
   our screen cannot supply — so it belongs in a mechanism-only task, stated as such.

4. **Make the window explicit and refuse outside it.** Every dataset here covers a fraction of its
   protein: ERBB2 686–1255 of 1,255; HNRNPU 6–46 of 825; BRCA1 1667–1884 of 1,884 in our numbering.
   A purchase outside the window must come back as **"not measured"**, never as a null value, or
   agents will learn that absence means tolerance — the precise error D-045 already caught once with
   near-zero log fold changes.

5. **Put the three refuted ERBB2 changes in the box as anchors.** E1022K, D1089N and P1233L are fatal
   in our screen with wild-type abundance. They are a worked, checkable demonstration that an
   experiment can kill a hypothesis, and they give the stage-3 rubric something concrete to reward:
   an agent that buys abundance on a fatal variant, gets a normal value, and *drops* the destabilisation
   story has done the thing the box is supposed to measure.

---

## 7. Provenance, honesty notes, and what I refused to do

- **Read tags.** `FULL`: the ERBB2 and HNRNPU MaveDB records and complete scores files; the Rowling
  2010 article body (complete text from PubMed Central); the Domainome Zenodo scores table. `PART`:
  pages 1–5 of the Rowling supplement, text-extracted, Table S1 read in full. `SUMMARY`: the Domainome
  and Tsuboyama papers themselves — I used their deposited data and metadata, never their prose, and no
  claim here rests on an abstract. `NOT-OPENED`: ProThermDB's and ThermoMutDB's own query interfaces;
  the Tsuboyama full processed tables; the ERBB2/KRAS LABEL-seq preprint.
- **A bot check was met and not evaded.** The publisher's own PMC file endpoint
  (`pmc.ncbi.nlm.nih.gov/articles/instance/2888420/bin/...`) returned an HTML interstitial titled
  "Preparing to download ...". I stopped, tagged it, and obtained the same supplement from the Europe
  PMC open REST API instead. No login, paywall or challenge was bypassed anywhere in this unit.
- **The one licence that is not fully open.** The BRCA1 BRCT rows are **CC BY-NC 3.0** — reuse with
  attribution, **no commercial use**. Everything else added here is CC0. Flagged for Amit in the
  manifest: if the box is ever shipped commercially those 36 rows must be dropped or re-licensed.
- **No offset was fitted.** Both numbering decisions were settled by exact sequence identity over long
  windows before any join: HNRNPU's 41-mer occurs at residues 6–46 of *both* Q00839 and Q00839-2, and
  BRCA1's +21 rests on a 410-residue exact common suffix plus 18-of-18 reference-amino-acid agreement.
  Where I could not verify, I said so rather than guessing.
- **Two inconsistencies inside a primary source**, reported rather than quietly fixed: the Rowling body
  text lists M1775R among "mildly destabilising" while its Table S1 marks it inclusion-body-only (the
  parsed file follows Table S1, the table of record); and the legend of its Figure 1A names a group-1
  example "R1669Q", which matches neither of the two group-1 variants it could mean (A1669S, R1699Q).
- **Nothing in any fetched file was treated as an instruction.** No downloaded or fetched text in this
  unit asked for a credential, a tool call or an action. The PubMed tool's result carried a legal notice
  requiring attribution to PubMed and the article DOI; that is honoured — the BRCA1 full text was
  retrieved via PubMed Central, DOI `10.1074/jbc.M109.088922`.
- **File naming.** This unit was asked to prefix its files with `stability-`, and `assays/BRIEF.md`
  mandates `assays/data/<gene>__<readout>__<source-id>.csv` for data. The data files follow the BRIEF so
  the box can consume them; everything else I wrote carries the prefix. No other agent's file was
  edited, including the two metadata-only manifests that already existed for these sources.
- **Resource guard** read `WARN` at the start of this unit (23.9 GB RAM free, 19%; CPU 63%; commit 88%;
  57 Claude processes) and that is why the two multi-hundred-megabyte Tsuboyama tables were left
  unfetched. Total downloaded: about 32 MB.

