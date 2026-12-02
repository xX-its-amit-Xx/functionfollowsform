# Fluorescence and proximity based protein binding assays: what the box can buy, and what it proves

Agent remit: assays that read out BINDING TO A NAMED PARTNER by light or by a split reporter —
two-hybrid and its descendants, bimolecular fluorescence complementation, fluorescence and
bioluminescence resonance energy transfer, split-luciferase, split-ubiquitin, and deep mutational
scans sorted on binding rather than on survival. Searched 2026-12-02. Files written are listed at
the end.

## The verdict in four sentences

The multiplexed repositories are exhausted for this assay type on our panel: `assays/CATALOGUE.md`
already holds every MaveDB binding score set that touches our 47 genes, and a fresh search found no
new multiplexed binding scan for any of them. But one large, openly licensed, non-multiplexed
resource was not in the box at all: **the IntAct / IMEx Consortium curated mutations data set**, a
single 33.7 MB tab-separated file in which each line is one amino-acid change tested in one named
interaction experiment, with the effect on binding recorded in a controlled vocabulary.
From it I parsed **242 schema rows: 109 distinct amino-acid changes, across 19 of our 47 genes,
against 65 named partners, all read out by fluorescence, luminescence or a split reporter.**
Thirteen of those genes — BAK1, BAX, BCL2L1, CUL3, FAS, HPRT1, NF1, NF2, NFE2L2, NRAS, RNH1, SOX10,
TFRC — are on the catalogue's "38 of 47 have nothing" list, so this is the first measurement of a
single amino-acid change the box holds for any of them.

## Abbreviations, spelled out here and again where they are used

Every term is written out at first use below as well; this list is so the file can be read alone.

- **PPI**, protein-protein interaction: two protein molecules sticking to each other by shape and
  charge complementarity rather than by a covalent bond.
- **Y2H**, yeast two-hybrid. **M2H**, the same trick in mammalian cells.
- **BiFC**, bimolecular fluorescence complementation: a fluorescent protein cut in two, each half
  stuck to one partner, so the cell glows only if the partners meet.
- **FRET**, fluorescence resonance energy transfer; **BRET**, bioluminescence resonance energy
  transfer: light handed from one dye to another across about 1 to 10 nanometres.
- **NanoBiT**, a commercial split-luciferase pair (Large BiT and Small BiT fragments of NanoLuc).
- **LUMIER**, luminescence-based mammalian interactome mapping: the prey carries a luciferase, the
  bait is pulled down, and light left in the pellet reports how much prey came with it.
- **DMS**, deep mutational scanning: make every change, select, count by sequencing.
- **MaveDB**, the public repository of multiplexed variant-effect score sets. **IntAct**, EMBL-EBI's
  molecular interaction database. **IMEx**, the consortium of interaction databases IntAct curates
  for. **PSI-MI**, the Proteomics Standards Initiative Molecular Interaction controlled vocabulary,
  in which every assay and every mutation effect has a stable identifier such as `MI:0055`.
- **OLS**, the EMBL-EBI Ontology Lookup Service, the public web service that serves PSI-MI terms.
- **CC BY 4.0**, the Creative Commons Attribution licence: reuse permitted with credit.
- **LFC**, log fold change, our screen's readout. **SPR**, surface plasmon resonance; **ITC**,
  isothermal titration calorimetry — both label-free biophysics, outside this agent's remit.
- **CAAX**, the four-residue tail (cysteine, two aliphatic residues, any residue) that marks a RAS
  protein for the lipid anchor that holds it at the membrane.

## What this assay type actually measures, down to the molecule

All of these assays answer one question — *are these two protein molecules close enough, often
enough, to count as bound?* — and they answer it by converting proximity into a signal a machine can
count. The mechanisms differ, and the differences are what determine what each one can prove.

**Two-hybrid (Y2H).** A transcription factor is a protein with two separable jobs: a DNA-binding
domain that finds a promoter, and an activation domain that recruits the polymerase machinery. Cut
them apart and neither works. Fuse the DNA-binding domain to protein A ("bait") and the activation
domain to protein B ("prey"). If A and B stick together, the activation domain is dragged to the
promoter the DNA-binding domain is sitting on, the reporter gene downstream switches on, and the
yeast can make the amino acid it was starved of — so it grows. Growth is the readout; binding is
the cause. The reporter is usually `HIS3` plus the drug 3-aminotriazole, which poisons the HIS3
enzyme, so only cells making a lot of it survive: that turns a yes/no into a crude dial.
*Why this and not a pull-down:* the readout happens inside a living cell at near-physiological
concentration, and no antibody is involved, so it does not inherit an antibody's specificity
problem. *What breaks if it were different:* the fusion must reach the nucleus, so a membrane
protein or one that needs a human-specific modification can score negative for reasons that have
nothing to do with its interface.

**Split-reporter complementation (BiFC, split-ubiquitin, NanoBiT, split-luciferase).** Same logic,
different reporter. A fluorescent protein's colour comes from a chromophore that forms only when the
protein's eleven-stranded barrel closes around it; split the barrel in two and the chromophore never
forms. Bring the halves within a few nanometres by fusing them to two partners that bind, and the
barrel reassembles and the cell glows. Split-ubiquitin instead reconstitutes a protease cleavage
site; NanoBiT reconstitutes an enzyme that burns a substrate and emits photons.
*Why this and not two-hybrid:* it works wherever the proteins actually live — at the membrane, in
the cytoplasm — not only in the nucleus. *The cost:* BiFC's reassembly is effectively irreversible,
so the signal integrates over time and a weak or transient contact can look as strong as a tight
one. That is the single most common misreading of a BiFC experiment.

**Resonance energy transfer (FRET, BRET).** No reporter is assembled. One partner carries a donor
dye (or a luciferase, for BRET), the other an acceptor dye whose absorption overlaps the donor's
emission. Excite the donor and, if the two dyes are within roughly 1 to 10 nanometres and favourably
oriented, the donor hands its energy straight to the acceptor through a dipole-dipole coupling
instead of emitting a photon itself. The transfer efficiency falls as the sixth power of the
distance, which is why FRET is a genuine molecular ruler and not just a proximity flag.
*Why this and not complementation:* it is reversible and quantitative, so it reports binding at
equilibrium and can be watched changing in real time. *The cost:* a sixth-power distance dependence
means a change that merely re-orients the two dyes, without weakening the interface at all, moves
the signal. A FRET change is evidence about geometry; only a titration makes it evidence about
affinity.

**The generalisable principle, which is the point worth carrying away.** Every one of these assays
works by coupling an unobservable molecular event to an observable one that amplifies it — binding
to growth, proximity to light, distance to a photon count. The same trick is the whole of modern
measurement: a pH meter couples proton activity to a voltage; a pregnancy test couples hormone
binding to a coloured line; our own base-editing screen couples cell death to a sequencing read
count. And every such coupling carries the same failure mode: the chain from the event to the signal
has steps of its own, and any of them can break while the event is fine. That is exactly the failure
D-045 found in our own screen — a near-zero LFC can mean "the change was tolerated" or "the edit
never happened", because the coupling from guide to edit can fail silently. Reading a coupled
measurement means asking *which link failed* before asking *what the biology is*.

## THE DATASET

One dataset, found and parsed. Its full schema row:

| field | value |
|---|---|
| gene | 19 of our 47: BAK1, BAX, BCL2L1, BRCA1, BRCA2, CUL3, ERBB2, FAS, HPRT1, HRAS, KRAS, NF1, NF2, NFE2L2, NRAS, RNH1, SOX10, TFRC, YAP1 (29 of 47 in the whole file, before the detection-method filter) |
| source_id | `imex_mutations` (per row: `imex_mutations__<interaction AC>__<feature AC>`) |
| title | IntAct / IMEx Consortium curated mutations data set, `mutations.tsv` |
| url | `https://ftp.ebi.ac.uk/pub/databases/intact/current/various/mutations.tsv` (byte-identical copy at `.../psimitab/features/mutations.tsv`) |
| licence | **CC BY 4.0**, quoted verbatim from IntAct's own licence page: "The terms of the Creative Commons Attribution 4.0 International (CC BY 4.0) License" apply to all IntAct data including the MITAB files and the web services |
| version | IntAct release served as `current` on 2026-12-02; dated release directories end at `2026-11-20/`. File `Last-Modified: Tue, 20 Oct 2026 20:51:02 GMT`, 33,676,305 bytes, `Content-Type: text/tab-separated-values` |
| SYSTEM | **varies per row and is recorded in the row.** Of the 242 parsed rows: 155 in *Saccharomyces cerevisiae* (two-hybrid), 29 in human HEK293T cells, 19 in vitro, 14 in a hamster line, 10 in unspecified human cells, 4 in *Escherichia coli* K12, and single-digit counts in HEK293, HCT116, HeLa, COS-1 and a mouse neuronal line |
| n_variants | 109 distinct amino-acid changes; 242 (change, partner, experiment) rows; 65 gene-partner pairs |
| DIRECTION | `lower_is_worse`, and it is **stated by the source, not inferred** — see the quoted definitions below |
| downloadable without login | **yes.** Plain anonymous HTTPS GET, HTTP 200, no login, no bot check, no paywall. Read method FULL: all 90,144 data lines parsed |
| read | **FULL** for the data file and FULL for the PSI-MI vocabulary definitions (read from the EMBL-EBI Ontology Lookup Service). **PART** for the IntAct licence page. The IMEx dataset paper (doi:10.1038/s41467-018-07709-6) was **NOT-OPENED** and is cited only as the dataset's identifier |

### Direction, with the sentences that establish it

This is the part that makes the dataset usable rather than suggestive. The effect on binding is not
a number the depositor chose; it is a term from the PSI-MI controlled vocabulary, and the vocabulary
defines each term. Read verbatim from the EMBL-EBI Ontology Lookup Service
(`https://www.ebi.ac.uk/ols4/api/ontologies/mi/terms?obo_id=MI:xxxx`) on 2026-12-02:

| PSI-MI term | verbatim definition | our ordinal |
|---|---|---|
| `MI:0573` mutation disrupting interaction | "Region of a molecule whose mutation or deletion totally disrupts an interaction strength or rate (in the case of interactions inferred from enzymatic reaction).." | **-2** |
| `MI:1128` mutation disrupting interaction strength | "Region of a molecule whose mutation or deletion totally disrupts an interaction strength." | **-2** |
| `MI:0119` mutation decreasing interaction | "Region of a molecule whose mutation or deletion decreases significantly interaction strength  or rate (in the case of interactions inferred from enzymatic reaction)." | **-1** |
| `MI:1133` mutation decreasing interaction strength | "Region of a molecule whose mutation or deletion decreases significantly interaction strength." | **-1** |
| `MI:2226` mutation with no effect | "A change in a sequence or structure in comparison to a reference entity due to a  insertion, deletion or substitution event that does not have any effect over an interaction when compared with the wild-type." | **0** |
| `MI:0382` mutation increasing interaction | "Region of a molecule whose mutation or deletion increases significantly interaction strength or rate (in the case of interactions inferred from enzymatic reaction)." | **+1** |
| `MI:1132` mutation increasing interaction strength | "Region of a molecule whose mutation or deletion increases significantly interaction strength." | **+1** |

So the ladder runs totally disrupted → significantly decreased → unchanged → significantly
increased, and **lower means less binding means worse**, which is `lower_is_worse` in the brief's
vocabulary. The ordinal is our encoding of the source's own ladder; it is a rank, not a measurement,
and the manifest says so.

Three further terms exist and were **dropped, counted, and the reason recorded**, rather than folded
in: `MI:0118` "mutation" (17 rows — the curator recorded a change tested but did **not** state the
effect, so these carry no direction and are useless by this project's own rule); `MI:2227` "mutation
causing" (creates an interaction absent in wild type, so it is not on the same scale); and the three
rate terms `MI:1129`/`MI:1130`/`MI:1131`, which describe an enzymatic **rate**, not a binding
strength.

### What is in it, per gene

Every row carries a named partner, because a binding assay with no named partner cannot verify an
interface mechanism. The "no effect" column is the one that matters most, and the next section says
why.

| gene | rows | distinct changes | named partners | rows calling NO EFFECT | methods |
|---|---|---|---|---|---|
| NF2 | 78 | 12 | 5: EIF3C, HGS, MED28, NF2 (self-association), SPTBN1 | 13 | two-hybrid; fluorescence imaging |
| HPRT1 | 30 | 11 | 5: HPRT1 (self-association), ISCU, NTAQ1, PRTFDC1, SDCBP | 8 | two-hybrid array; validated two-hybrid |
| ERBB2 | 27 | 5 | 15: AARSD1, CACYBP, GRB2, HSP90AA1, MLF1, MLF2, NUDC, NUDCD3, PSMD2, PTPN11, PTPN6, PTPRR, SHC1, STIP1, UNC45B | 2 | LUMIER; split-ubiquitin |
| HRAS | 17 | 10 | 6: LGALS1, PIK3CA, RAF1, RALGDS, RASSF5, RIN1 | 0 | two-hybrid; FRET; fluorescence |
| BRCA2 | 14 | 13 | 4: PALB2, PDS5B, RAD51, SEM1 | 1 | two-hybrid; BiFC; FRET; fluorescence |
| NFE2L2 | 13 | 5 | 6: APEX1, BRPF3, CERS2, IRF2, KPNA2, RELA | 0 | two-hybrid array |
| FAS | 11 | 10 | 4: FADD, FAS (self-association), RIPK1, SUMO1 | 0 | two-hybrid; FRET |
| NF1 | 11 | 11 | 1: SPRED1 | 6 | two-hybrid |
| BAK1 | 6 | 6 | 1: BCL2L1 | 6 | two-hybrid array |
| BRCA1 | 6 | 3 | 2: BAP1, BARD1 | 0 | two-hybrid; GAL4/VP16 complementation |
| RNH1 | 6 | 4 | 3: ANG, RNASE1, SDCBP | 1 | two-hybrid array; fluorescence spectroscopy |
| BCL2L1 | 4 | 2 | 4: BAD, BAK1, BAX, BECN1 | 2 | two-hybrid array; fluorescence polarisation; fluorescence |
| KRAS | 4 | 3 | 2: GPR31, RAF1 | 0 | FRET; confocal fluorescence microscopy |
| NRAS | 4 | 4 | 1: RAF1 | 0 | FRET |
| TFRC | 4 | 4 | 1: TF (transferrin) | 0 | fluorescence spectroscopy; FACS |
| BAX | 3 | 2 | 2: BCL2, BCL2L1 | 0 | two-hybrid; fluorescence |
| SOX10 | 2 | 2 | 1: UBE2I | 0 | two-hybrid |
| CUL3 | 1 | 1 | 1: KLHL3 | 1 | two-hybrid array |
| YAP1 | 1 | 1 | 1: TP53BP2 | 0 | two-hybrid |
| **total** | **242** | **109** | **65 pairs** | **40 (17%)** | |

## WHICH MECHANISM CLAIMS CAN THIS ASSAY TYPE VERIFY OR REFUTE?

This is the question that decides whether the assay type belongs in the box, so it is answered with
rows from the file rather than in general terms. Every claim below is phrased as the box would need
it: what an agent would have to assert, and what the purchase does to that assertion.

### It REFUTES destabilisation, and that is its sharpest single power

Claim an agent might make: *"this change kills the cell by destabilising the protein"*. Our own
D-306 makes that the prior: buried polar changes are enriched 2.29x and buried bulk 2.15x among
fatal missense, against a protein-protein interface at only 1.15x, over 14,059 rows. So
destabilisation is the hypothesis an agent will reach for, and it is the one the box most needs to
be able to knock down.

**A single binding assay cannot knock it down.** If the protein is degraded, every partner is lost,
and a lost partner is exactly what a destabilised protein looks like. One binding measurement cannot
tell a broken interface from a missing protein.

**Several partners CAN knock it down, and the file contains the cases.** If any partner is retained
at wild-type strength, the protein must be present, folded enough to present a surface, and reaching
the compartment where the assay reads — so destabilisation is **refuted**, not merely unsupported:

- **HPRT1 P38S** (hypoxanthine-guanine phosphoribosyltransferase, proline 38 to serine) abolishes
  binding to **four** named things — its own self-association, ISCU, NTAQ1 and SDCBP — and leaves
  binding to **PRTFDC1 unchanged** (`MI:2226`, no effect). A degraded protein cannot bind PRTFDC1.
  **HPRT1 C206Y** gives the identical five-partner pattern. So for both changes the box can say:
  not destabilisation; four specific contacts lost, one retained.
- **NF2 T352M** (merlin, threonine 352 to methionine) *increases* binding to EIF3C and to HGS while
  *decreasing* its own self-association and SPTBN1 binding. A protein that binds more of two
  partners is unambiguously there. Destabilisation refuted; the lesion is a change in surface
  preference, not in amount.
- **BCL2L1 G138A** (BCL-xL, glycine 138 to alanine) decreases BAX binding and abolishes BECN1
  binding. Two partners, two different magnitudes, from one change — a selective lesion, not a
  global loss.

**The design consequence for the box, and it argues for a rule D-044 does not yet state:** the
stepwise chain (abundance → activity → binding) is cheap-first for a reason, but a *second* binding
partner is often cheaper than an abundance assay and does much of the same work. An agent that buys
two partners before buying abundance is not making a mistake; it is buying a cheaper refutation of
the same claim. Pricing should let it.

### It REFUTES "this position is an interface residue", at single-substitution resolution

Claim: *"residue X sits in the interface, so changing it breaks the partnership"*. This is
position-level reasoning, and it is what our own tooling does — BE3D's neighbour averaging, and every
burial or interface statistic we compute, including D-306's — because a structure annotates a
*position*, not a substitution.

**NF1 residue 1204, two substitutions, opposite answers:** R1204W **decreases** SPRED1 binding
(`MI:0119`), R1204L **decreases** it, and **R1204G has no effect at all** (`MI:2226`). Same residue,
same partner, same assay, same paper. So "1204 is a SPRED1-interface residue" is true of the
position and false of one of its substitutions. An agent that reasons from burial or from an
interface annotation alone would call all three the same way and be wrong once in three.

The same file refutes the converse too: NF1 **D1217G** totally disrupts SPRED1 binding (`MI:1128`)
while **A1202S**, **L1211R**, **R1276P**, **Q1515R** and **G1519E** have no effect — six of eleven
tested changes in the neurofibromin GTPase-activating-protein-related region leave the SPRED1
contact intact. Interface membership is not inherited by neighbours.

### It REFUTES an interface mechanism outright, when every tested partner is unaffected

Claim: *"this change acts by losing a protein contact"*. **All six tested BAK1 changes — Q73L, Q98E,
T103M, E120V, L163V, R169Q — are `MI:2226`, no effect, on BAK1's binding to BCL2L1.** BAK1 and
BCL-xL are the executioner and the guard of mitochondrial apoptosis; that contact is the one that
decides whether the cell dies. Six changes, measured, none of them touches it. For those six the box
can say "not by this interface" with a measurement behind it — which is a different and stronger
statement than "we found no evidence".

This is the class of row the box has never had. Our screen's near-zero LFC is ambiguous between
tolerated and never-edited (D-045); a `MI:2226` call is an actively measured null on a named
mechanism, in a system where the change definitely exists because it was built into a plasmid.

### It NAMES the lost interface, which turns "lost interface" from a guess into a measurement

Claim: *"the cell dies because the protein can no longer signal"*. A fitness readout merges every
route to that. Here the route is named:

- **FAS E261K and E272K** both totally disrupt FAS binding to **FADD**, measured by fluorescence
  resonance energy transfer. FADD (Fas-associated death domain protein) is the adaptor that FAS
  recruits through a death-domain-to-death-domain contact; FADD then recruits caspase-8, and that is
  the first irreversible step of extrinsic apoptosis. So the mechanism statement is complete and
  molecular: the lysine's positive charge replaces the glutamate's negative one at the death-domain
  surface, the electrostatic complementarity with FADD's death domain is destroyed, no adaptor is
  recruited, no caspase is activated.
  **And these two are reachable by our editors.** A cytosine base editor changes C to T on whichever
  strand the guide exposes, which reads as C→T or G→A on the coding strand; glutamate to lysine
  (GAA→AAA) is the only charge flip that gives — exactly as our 26-substitution figure says. So FAS
  E→K is a change our screen can make *and* a mechanism this file measures.
- **HRAS** carries six separately named partners (LGALS1, PIK3CA, RAF1, RALGDS, RASSF5, RIN1) — the
  same multi-effector logic that makes KRAS the box's richest gene, now available for HRAS too, and
  including HRAS **E31K**, another reachable charge flip, which decreases RASSF5 binding.
- **ERBB2** carries fifteen named partners, of which GRB2, SHC1, PTPN11, PTPN6 and PTPRR are the
  signalling-relevant ones and the other ten are chaperone and proteasome components — which is
  itself informative, because a change that *increases* HSP90AA1, STIP1 and PSMD2 binding is a
  change the cell's quality-control machinery has noticed, i.e. indirect evidence of misfolding from
  a binding assay.

### It discriminates the case D-044 step 4 was written for, and it corrects the rule

D-027 and D-044 step 4 state the discriminating purchase: *every tested partner lost at once WITH
normal abundance means an upstream cofactor or nucleotide defect, not a lost interface* — KRAS S17N
being the proof, because serine 17 is the P-loop residue holding the beta-phosphate of GTP, so
losing the nucleotide loses every effector together.

**HPRT1 P38S and C206Y show the rule needs its boundary stated.** Each loses four of five tested
partners. Under a loose reading of "every tested partner lost" they would be filed as cofactor
defects. They are not: PRTFDC1 binding is intact, so the protein is there and folded. The rule has
to be *every tested partner, with no exception*, and the exception is what carries the information.
A single surviving partner is worth more than four lost ones, because it is the one that fixes the
protein's existence.

## WHAT IT CANNOT VERIFY, AND THE CONFOUNDS A NAIVE READER WOULD MISS

### Cannot

1. **It cannot verify destabilisation.** There is no abundance axis anywhere in this file. It can
   *refute* destabilisation (above) when a partner survives; it can never *establish* it. A row
   reading "all partners lost" is exactly as consistent with "no protein" as with "no surface". That
   asymmetry — refutes but cannot confirm — is the whole shape of this assay type's value, and it is
   why it belongs *after* an abundance purchase in the chain rather than instead of one.
2. **It cannot verify catalytic loss.** HPRT1's transferase turnover, NF1's GTPase-activating
   acceleration, ERBB2's kinase activity: binding is silent on rate. PSI-MI keeps separate terms for
   rate (`MI:1129`, `MI:1130`, `MI:1131`) precisely because they are a different measurement, and
   those rows were dropped here for that reason, counted in the manifest.
3. **It cannot verify mislocalisation.** A two-hybrid fusion is dragged into the nucleus by its
   DNA-binding domain whatever the variant's real address, so a protein that in a human cell never
   leaves the endoplasmic reticulum can score as a perfectly good binder. Localisation needs imaging
   (the VarChAMP score set, `urn_mavedb_00001237-a-1`), not this.
4. **It cannot verify anything requiring a human post-translational modification.** 155 of the 242
   rows are in yeast. Yeast does not reproduce human tyrosine-phosphorylation patterns, so a contact
   that exists only on a phosphorylated protein — most of ERBB2's GRB2, SHC1 and PTPN11 biology —
   reads as absent in yeast for a reason that has nothing to do with the variant.
5. **It cannot verify a death route.** Lost FADD binding is a mechanism; whether *this* cell line
   dies of it is a separate measurement in a separate system. D-018's objection stands untouched.

### The confound a naive reader would miss, and it is the opposite of our screen's

**In a two-hybrid, the NEGATIVE result is the contaminated one.** The chain is: plasmid delivered →
fusion expressed → fusion folded in yeast → fusion reaches the nucleus → partners bind → activation
domain recruits polymerase → reporter transcribed → enzyme made → cell survives selection → colony
visible. Any link can fail. So "no growth", which the curator records as `MI:1128` totally
disrupting, has many causes besides "no binding": the variant made the fusion unstable *in yeast*,
or it introduced a cryptic degradation signal, or the construct simply expressed badly that day.
A positive two-hybrid is strong evidence (something physical had to happen); a negative is weak.

**Our base-editing screen has the identical defect pointing the other way.** D-045 established that
a near-zero LFC is contaminated, because the edit may never have been made — so in our screen the
*null* is unreliable and the *strong negative* informs. In a two-hybrid it is the reverse: the
*null* (`MI:2226`, no effect) is the reliable call, because a protein that produced a wild-type
signal demonstrably existed, folded and bound; and it is the *disruption* that is contaminated.

An agent that learns "zeros are untrustworthy" from the base-editing data and carries it into the
binding data will throw away this file's best rows and trust its worst. **The box must state this
inversion explicitly**, in the same place and the same tone as the D-045 disclosure, or it is again
scoring agents on a fact about the assay that it withheld. The general principle, worth carrying to
any new assay: *find which end of the measurement the failure mode contaminates before you decide
which end to trust. It is not the same end in every assay, and the instinct transfers wrongly.*

### Five more confounds, each with the row it applies to

- **LUMIER is a pull-down with a light readout, not a proximity assay.** 24 of the ERBB2 rows are
  LUMIER: the prey carries a luciferase, the bait is immunoprecipitated, and photons in the pellet
  report co-purification. Mechanically that is an antibody experiment, so it inherits washing
  stringency and antibody specificity artefacts that a true in-cell proximity assay does not. It is
  in this file because the readout is luminescence; a reader who files it with FRET will overstate
  how "in-cell" it is.
- **Bimolecular fluorescence complementation is effectively irreversible.** Once the two halves of
  the fluorescent protein have folded around each other, they do not come apart, so the signal
  integrates every encounter over hours. A transient, weak contact and a tight constitutive one can
  give the same brightness. BiFC answers "did they ever meet"; it does not answer "how tightly do
  they hold". Four of the BRCA2 rows are BiFC.
- **Resonance energy transfer falls as the sixth power of distance and depends on dye orientation.**
  A variant that rotates one domain without weakening the interface at all moves the transfer
  efficiency. All eleven FRET interactions here — including the FAS/FADD rows the section above
  leans on — report geometry, and only a titration converts that into affinity.
- **Self-association rows behave like an abundance proxy, not an interface measurement.**
  `binding:HPRT1` on HPRT1, `binding:NF2` on NF2, `binding:FAS` on FAS. Losing self-association can
  mean a lost dimer interface, or a protein too unfolded to dimerise at all. 22 NF2 rows and 20
  HPRT1 rows are self-association, so this is not a corner case: it is a third of the file's largest
  two genes. These rows should not be used to refute destabilisation — they are the rows most
  likely to *be* destabilisation.
- **Curation is not measurement, and two curated experiments can disagree.** **NF2 V219M is recorded
  as both `MI:1132` (increasing HGS binding) and `MI:2226` (no effect on HGS binding)**, from two
  different experiments. That disagreement is real data about reliability — the same thing a second
  guide buys in our screen (D-030, D-044) — but it also means a `0` can be one laboratory's reading
  of an underpowered figure. The strength of a "no effect" call is the paper's statistical power,
  which this file does not carry.
- **The ordinal is not comparable across rows.** `-2` from a yeast two-hybrid (no colonies) and `-2`
  from a FRET experiment (no transfer) are different magnitudes of claim about the same word. And
  there is no shared internal control between two rows from two papers, because this is not a
  multiplexed assay. `n_replicates` is empty on all 242 rows for that reason, not by oversight.

## HOW MUCH OF IT THE BOX CAN ACTUALLY USE

Two numbers bound the value, and both are small. They are given with their measure.

**19% of rows name a substitution our editors can make.** Of the 242 rows, **45 (19%)** name a
ref→alt pair reachable by a single C→T or G→A change, covering **21 distinct changes** across BAK1,
BCL2L1, BRCA2, FAS, HPRT1, HRAS, NF1, NF2, RNH1 and TFRC. **35 rows (14%) are alanine
substitutions**, the classic alanine scan, which our cytosine editors cannot make at all. The
measure: I enumerated the standard genetic code, applied every single C→T and G→A substitution at
every codon position, and collected the resulting amino-acid pairs. That procedure independently
reproduces this project's own established figures — **26 reachable ref→alt pairs, proline never
introduced, and glutamate to lysine the only reachable charge flip** — so the reachability filter is
checked against something, not asserted. Script: `assays/binding-reachability-check.py`.

**Four changes carry BOTH a measured binding mechanism and a lethality readout in our screen.**
Joined on exact (gene, position, reference residue, alternative residue) against
`C:\Temp\ffff\curated\guide_lfc.csv`, excluding the four positions whose numbering is UNVERIFIED:

| change | partners measured | per-guide LFC, all five cell lines |
|---|---|---|
| **NF2 T352M** | 4 partners: EIF3C **+1**, HGS **+1** and **0**, NF2 self **-1**, SPTBN1 **-1** | 6 guides: A375 +0.510, +0.314; HA1E -0.041; HAP1 +0.282; MELJUSO +0.286; OVCAR8 +0.204 |
| **HPRT1 T168I** | self-association **-2** | 6 guides: A375 +0.342, -0.003; HA1E -0.025; HAP1 -0.007; MELJUSO +0.185; OVCAR8 -0.210 |
| **NF1 R1204W** | SPRED1 **-1** | 12 guides: A375 +0.246 to +0.524; HA1E +0.310, +0.910; HAP1 +0.491, +0.475; MELJUSO +0.342, +0.512; OVCAR8 +0.246, +0.212 |
| **HRAS E31K** | RASSF5 **-1** | 6 guides: A375 +0.150, +0.173; HA1E +0.377; HAP1 +0.112; MELJUSO +0.258; OVCAR8 +0.236 |

**Read this honestly: all four are non-fatal.** Every LFC is near zero or positive, which under
D-045 means tolerated *or* never edited. So these four cases can test the chain in one direction
only — "a measured interface lesion that did **not** kill the cell" — and cannot demonstrate a
mechanism causing death. That is still worth having, because it is the direction the box currently
has no cases for at all, and because a mechanism without a death is exactly the counterexample an
over-confident agent needs. But it is not a graded task-3 set, and it should not be presented as
one. By comparison D-050's 18 BRCA1 cases remain the project's only paired set of real size.

**NF2 T352M is the single richest case in the box for this assay type**: one change, four named
partners with three different directions, a disagreement between two experiments on one of them, and
guide-level lethality in all five cell lines. If the box wants one worked demonstration that a
multi-partner purchase changes an agent's conclusion, that is the case to build it on.

## GENES SEARCHED AND FOUND NOTHING FOR

A zero is a property of the measure until shown otherwise, so the measure is written out first.

**What was searched.** (1) The whole IntAct / IMEx curated mutations data set, all 90,144 data lines,
matched on the `Affected protein symbol` column restricted to human (`9606 - Homo sapiens`), then
every surviving interaction accession resolved against the IntAct REST web service for its PSI-MI
detection method. (2) A second, independent route into the largest single yeast-two-hybrid variant
study, Fragoza et al. 2019 — see below. (3) Fresh web searches for multiplexed binding scans on this
panel: a multiplexed NanoBiT or bioluminescence-resonance-energy-transfer variant library in
mammalian cells; a 2024-2025 barcoded two-hybrid deep mutational scan with a named partner; a
saturation scan of the BCL-2 family (BAX, BAK1, BCL2L1, BCL2L2, MCL1, PMAIP1) read out by binding; a
deep mutational scan of NFE2L2 against KEAP1; and recent large-scale bindingPCA / double-deep
protein-fragment complementation work. (4) `assays/CATALOGUE.md` for everything MaveDB already
yielded, which was not re-derived.

**A. Eighteen of the 47 have ZERO rows anywhere in the mutations file, by any detection method:**
`ARNT`, `EEF2`, `ELOF1`, `FBXO42`, `FOXA2`, `HNRNPU`, `KPNB1`, `NUDT5`, `PAX8`, `PEX10`, `PEX6`,
`POLR1C`, `PSMA6`, `RPS20`, `SLC25A28`, `SNRPD1`, `STEAP3`, `TNFSF10`.
So for these, no curated experiment in IMEx has ever tested a single amino-acid change of the human
protein in any interaction assay. Combined with the catalogue's MaveDB zero, these eighteen genes
now have two independent negatives.

**B. Ten more have rows in the file but NONE by a fluorescence, luminescence or split-reporter
method:** `BCL2L2`, `CD33`, `CD81`, `ICAM1`, `MCL1`, `MED12`, `PELP1`, `PIK3CA`, `PMAIP1`, `SF3B1`.
Their rows exist and are real, but they come from co-immunoprecipitation, pull-down, surface plasmon
resonance, isothermal titration calorimetry, crystallography or enzymatic assays. **Those rows are
outside this agent's remit, not outside the box's reach** — PIK3CA alone has 76 human rows and
MCL1 6, and an agent working the affinity/biophysics or immunoprecipitation assay types should parse
them. I have deliberately left them, and the counts are in the manifest so nothing is lost.
This is the most important caveat on my own negatives: **"no fluorescence/proximity binding data" is
not "no binding data"**, and for these ten genes the difference is the whole answer.

**C. No new multiplexed binding scan exists for any of the 47.** Searched as above and found nothing
for the BCL-2 family in particular. What the searches *did* surface is worth recording because it
explains the gap: the large multiplexed BCL-2-family binding work (Dutta and Keating and successors,
yeast surface display of more than 450,000 library members against MCL-1 and BCL-xL) mutates the
**BIM BH3 peptide**, i.e. `BCL2L11`, which is **not one of our 47**, while MCL1 and BCL2L1 appear
only as the fixed *partners*. So that literature measures the wrong side of the interface for us. The
same holds for the recent large double-deep protein-fragment complementation work, which covers SH3
and PDZ domains and KRAS; the KRAS part is already in `assays/CATALOGUE.md`.

**D. The second-way check, which changed its own answer.** Fragoza et al. 2019, *Nature
Communications* 10:4141, doi:10.1038/s41467-019-11959-3, CC BY 4.0, is the largest single
yeast-two-hybrid variant study (2,009 missense variants over 2,185 interactions). I fetched its
Supplementary Data 2-4 from Springer's static host (PMC's copies returned an interstitial HTML page,
not the spreadsheets; read method FULL for the four spreadsheets, PART for the article page) and
searched them for our 47 genes **by symbol: zero hits across all four files.** That zero was an
artefact of my measure — the tables key on UniProt accessions and Entrez gene identifiers, not on
symbols. Re-matching on accessions and gene identifiers resolved from UniProt for all 47 symbols
found, as the **mutated** protein: **HPRT1 18 rows, BAK1 6, BCL2L1 2, CUL3 1, RNH1 1**; and as the
**partner only**: CUL3 12, HPRT1 10, BCL2L1 9, POLR1C 3, NFE2L2 2, BAK1 1. Appearing only as a
partner gives us nothing on the variant side, so **POLR1C stays in list A** despite being named in
the file — a variant in someone else's protein is not a variant in ours.
*And the check's verdict on the primary route:* every one of those target-side rows is already in the
IntAct file under PubMed identifier 31515488, with matching counts. **So IntAct's curation of the
largest Y2H variant study is complete for our genes, and the single mutations file is a sufficient
entry point for curated two-hybrid variant data.** That is worth more than the rows: it means a
later agent need not chase supplements paper by paper.

**What this measure would still miss, and therefore what a later unit should do.** (i) Papers IMEx
has not curated — curation is manual and lags publication, so a 2025 or 2026 two-hybrid or NanoBiT
result may simply not be in yet. (ii) Interactions with non-protein partners: RNA, DNA and lipid
contacts were dropped here (5 rows were DNA baits from one-hybrid experiments). (iii) Non-human
orthologue experiments: 157 rows for our symbols are mouse, hamster, *Arabidopsis*, bovine, dog, rat
or *Schizosaccharomyces*, and a mouse Nf2 variant's interaction is evidence about the mouse protein.
(iv) Eight rows whose partner IntAct records only as a UniProt entry name (`B4DYC6_HUMAN`,
`Q96BE0_HUMAN`, `Q53FC7_HUMAN`) with no gene symbol — recoverable by one more UniProt lookup.
(v) Everything behind a login, which was never attempted.

## WHAT I TOUCHED, AND WHAT I REFUSED

- No login, paywall or bot check was met or evaded. Every HTTP request returned 200 on a public
  endpoint. One route was abandoned rather than worked around: PMC's supplementary-file URLs for
  Fragoza 2019 serve an interstitial "Preparing to download" HTML page instead of the spreadsheet;
  I used the publisher's own open-access static host instead, which is the same CC BY 4.0 file.
- Downloaded data lives only in `C:\Temp\ffff-assays\binding\` (and `...\binding\fragoza\`), every
  parsing script lives elsewhere, every data path was passed as an argument, and every reader was
  run as `python -P`. No downloaded file was executed or imported.
- No prompt-like or instruction-like text was found in any fetched record. Nothing asked for a key,
  a credential, or an action on the user's behalf.
- Nothing in `assays/data/`, `assays/manifest/` or `assays/CATALOGUE.md` was edited; every file I
  wrote is new and prefixed `binding-`.

## FILES WRITTEN

In the repository (`D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform\assays\`):

- `binding-FINDINGS.md` — this file.
- `binding-imex-parsed.csv` — **242 rows in exactly the `assays/BRIEF.md` column order**
  (`gene,uniprot,position,ref_aa,alt_aa,readout,value,unit,direction,system,cell_line,n_replicates,source_id`).
  Every `readout` is `binding:<PARTNER>` with the partner as a gene symbol; every `direction` is
  `lower_is_worse`; every `system` names the assay, the host organism and the PSI-MI method
  identifier. `cell_line` is empty where the host is yeast, bacteria or in vitro, and
  `n_replicates` is empty throughout because the source is not multiplexed.
- `binding-imex_mutations.json` — the manifest entry, with the licence sentence, the file version
  and `Last-Modified`, the full caveat list, the verified numbering findings, and the counts of
  every class of row dropped and why.
- `binding-parse-imex.py` — the parser (the one that produced the CSV).
- `binding-fetch-methods.py` — the detection-method join against the IntAct REST web service.
- `binding-reachability-check.py` — the genetic-code enumeration that both filters for
  base-editor-reachable changes and re-derives the project's 26-substitution figure as a check.

Downloaded data, kept out of the repository, in its own directory as the rules require:

- `C:\Temp\ffff-assays\binding\mutations.tsv` — 33,676,305 bytes, the IntAct/IMEx mutations file.
- `C:\Temp\ffff-assays\binding\parsed\binding-imex-parsed.csv` — the parser's output (copied in).
- `C:\Temp\ffff-assays\binding\fragoza\SP5.xlsx` … `SP8.xlsx` — Fragoza 2019 Supplementary Data 1-4,
  used only for the second-way coverage check.

## THREE THINGS THE BOX SHOULD DO WITH THIS

1. **Price a SECOND PARTNER, and price it below an abundance assay.** The refutation of
   destabilisation that this assay type offers comes from the *second* partner, not the first
   (HPRT1 P38S, NF2 T352M). D-044's chain puts abundance first because it is cheap; two binding
   purchases do the same job and the menu should let an agent discover that.
2. **State the confound inversion, next to the D-045 disclosure.** In our base-editing data the null
   is contaminated; in a two-hybrid the disruption is. An agent told the first and not the second
   will reason backwards, and the box will be scoring it on a withheld fact — the exact defect D-045
   names.
3. **Do not present the four paired changes as a task-3 evaluation set.** Four cases, all non-fatal,
   is a demonstration and a counterexample generator, not a graded set. Say so in the box.
