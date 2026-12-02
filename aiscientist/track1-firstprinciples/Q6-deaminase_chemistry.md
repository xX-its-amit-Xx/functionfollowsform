# Q6 — Deaminase chemistry: which cytosines a cytidine deaminase actually reaches

**Track 1 (data-agnostic first principles) → declared input to Track 3 (network and data).**
Author: Track 1 Queen Q6. Date: 2026-12-02. Data file: `Q6-deaminase_preference.csv` (25 rows).
Provenance and limits: `Q6-deaminase_chemistry-PROVENANCE.md`. Worker spec: `Q6-SPEC-editing-propensity-input.md`.
Register entries: `Q6-INPUT-REGISTER.md`.

**Terms used here, spelled out once each.** A *base editor* is a fusion protein: a CRISPR-associated
protein 9 (Cas9) that has been crippled so it cannot cut both strands of the double helix, joined to an
enzyme that chemically alters one DNA base. *Cytidine deaminase* means an enzyme that strips the amine
group (a nitrogen with two hydrogens, –NH₂) off carbon 4 of the six-membered ring of cytosine, turning
cytosine into uracil; uracil is then read by the cell's copying machinery as thymine, so the final result
is a cytosine-to-thymine change. *rAPOBEC1* is the rat version of apolipoprotein-B messenger-RNA-editing
enzyme, catalytic subunit 1 — the deaminase inside the editors used in our screens. *ssDNA* is
single-stranded DNA, one strand with no partner. The *–1 position* means the DNA letter immediately
before the target cytosine, reading along the strand in the 5′→3′ direction. *A3A* and *A3B* are human
APOBEC3A and APOBEC3B, cousins of APOBEC1. *Protein Data Bank (PDB)* is the public archive of
experimentally determined three-dimensional protein structures. *UniProt* is the public protein
sequence-and-annotation database.

---

## 1. The answer in five lines

1. The chemical preference is real and its DIRECTION is well sourced: a cytosine preceded by thymine is
   the best substrate, and a cytosine preceded by guanine is the worst. For rAPOBEC1 tethered inside a
   base editor the measured order is **TC ≥ CC ≥ AC > GC** (`P01`, Komor 2016, read FULL).
2. **There is a real structural explanation for why thymine wins — but it is not for our enzyme.** It
   comes from crystal structures of A3A and A3B bound to single-stranded DNA (`P13`–`P15`,
   `P17`, Shi 2017, read PART). It is transferred to APOBEC1 by homology, which is an inference.
3. **No structure of APOBEC1 bound to DNA exists, and no rat APOBEC1 structure exists at all.** Checked
   two independent ways in the PDB (`P20`). The one APOBEC1 structure is human, maltose-binding-protein–
   fused, carries six engineering mutations including a catalytically dead one, and contains no DNA. That
   paper never mentions a 5′-nucleotide preference at all (`P21`): it is **silent on the question, which
   is not evidence against it.**
4. For rAPOBEC1 the preference is therefore **an observed frequency, not a mechanism we can source.**
   Worse, the magnitudes are not even in the text of the primary records — they live in figures
   (Komor 2016 Fig. 2a/2b; Arbab 2020 heat maps) that were not opened. **So Track 3 must encode the
   preference as an ORDER, with one weight fitted on validation, not as hard-coded numbers.**
5. **The single most important thing in this hand-off is a caveat, not a value.** Tethering a deaminase
   to Cas9 can destroy its intrinsic motif preference outright: A3A-BE3 showed **no** preference for its
   cognate TCG over a bystander GCT until the enzyme was re-engineered (`P07`, Gehrke 2018, read FULL).
   And across eight base editors, target sequence motifs explain only **15–32% of the variance in editing
   efficiency on held-out sequences** (`P10`, Arbab 2020). A 5′-base rule is a weak prior, correctly
   signed, with a measured ceiling.

---

## 2. The preference table

Every row's full citation, read method, section, sample size and caveat is in
`Q6-deaminase_preference.csv`. This is the compressed view. **"Mechanism" means a primary record states a
physical reason; "frequency" means a primary record reports only a rate or an ordering.**

| id | 5′ base at –1 | system | order / value | mechanism or frequency | primary source | read |
|---|---|---|---|---|---|---|
| P01 | T, C, A, G | rAPOBEC1 tethered (BE1), in vitro | **TC ≥ CC ≥ AC > GC** | frequency | Komor 2016 *Nature* | FULL |
| P02 | G | rAPOBEC1 tethered (BE1), in vitro | only 5′-G lowers efficiency; otherwise context-independent | frequency | Komor 2016 *Nature* | FULL |
| P03 | G | rAPOBEC1 in BE3, human cells | lower for **some but not all** 5′-G targets | frequency | Komor 2017 *Sci Adv* | FULL |
| P04 | T, C | free APOBEC1 | TC or CC preferred | frequency (SECONDHAND) | Harris 2002; Petersen-Mahrt 2003 | ABSTRACT; full texts **NOT-OPENED** (HTTP 403) |
| P05 | beyond –1 | rAPOBEC1 | no preference beyond one nucleotide from the target C | frequency | Komor 2016 *Nature* | FULL |
| P06 | G | BE3 with the deaminase swapped | CDA1 and AID edit 5′-GC better → the deficit is the deaminase's, not Cas9's | frequency | Komor 2017 *Sci Adv* | FULL |
| P16 | T, C, A, G | **A3A**, free enzyme | T > C ≫ A ≈ G | frequency | Shi 2017 *NSMB* | PART |
| P13 | T | **A3A / A3B** + ssDNA crystal structures | U-shaped DNA; target C and –1 T flipped out; –1 T read by Asp131 | **MECHANISM** | Shi 2017 *NSMB* | PART |
| P14 | T vs C | **A3A** point mutants | D131A relaxes, D131T retains, **D131E switches the preference to C** | **MECHANISM, causally tested** | Shi 2017 *NSMB* | PART |
| P15 | T | **A3A** + 5-substituted thymine | the methyl group contributes **nothing** to the preference | **MECHANISM** | Shi 2017 *NSMB* | PART |
| P17 | target C | **A3A / A3B** | zinc site His70/Cys101/Cys106, catalytic Glu72, C4 amine poised for the zinc-stabilised tetrahedral intermediate | **MECHANISM** | Shi 2017 *NSMB* | PART |
| P18 | target C | **rat apobec-1 itself** | zinc: His61, Cys93, Cys96; catalytic: Glu63 | **MECHANISM** | MacGinnitie 1995 *JBC* | ABSTRACT |
| P19 | target C | rat APOBEC1, UniProt P38483 | ACT_SITE 63; Zn binding 61/93/96 — **evidence code ECO:0000250, by similarity** | MECHANISM (inferred in the record) | UniProt P38483 | FULL |
| P20 | — | APOBEC1, any species | **no DNA-bound structure; no rat structure at all** | **NEGATIVE, two measures** | RCSB PDB | FULL |
| P21 | — | the APOBEC1 structure paper | **0 mentions of any 5′ preference** | **NEGATIVE / SILENT** | Wolfe 2020 *NAR Cancer* | PART |

---

## 3. The mechanism, down to the atoms — and whose enzyme it belongs to

This is the part Track 3 asked for, and it is the part where the species boundary matters most.

**Step 1: the base must leave the double helix.** A cytidine deaminase cannot work on a base that is
stacked inside a duplex and hydrogen-bonded to its partner guanine; the chemistry it performs happens at
carbon 4 of the ring, which points into the helix interior. In a base editor, Cas9 opens the needed
single-stranded bubble: when the guide RNA pairs with one strand, the other strand is displaced, and
about five nucleotides of it become accessible (D-045 already records this). In the A3A and A3B crystal
structures the exposed strand then does something more specific: it **bends into a U shape, and the target
cytosine together with the –1 thymine are flipped out of the stack toward the protein**, their
sugar–phosphate backbone rotated relative to the neighbours (`P13`). So two bases, not one, are lifted
out — and that is precisely why the –1 base has any say at all.

**Step 2: the target cytosine is buried in a zinc pocket.** The flipped cytosine inserts deep into a
pocket holding a single zinc ion, coordinated by one histidine and two cysteines (His70, Cys101, Cys106 in
A3A numbering; His61, Cys93, Cys96 in rat apobec-1 — `P17`, `P18`). A glutamate sits beside it (Glu72 in
A3A; **Glu63 in rat apobec-1**, where mutating it to glutamine abolishes activity). A water molecule bound
to the zinc is modelled in the structure (`P17`, Fig. 5 legend). The zinc's positive charge pulls electron
density off that water, making it a far better nucleophile — an attacking species — than free water. The
cytosine's carbon-4 amine donates a hydrogen bond to a backbone carbonyl oxygen and is **"positioned to
form the zinc-stabilized tetrahedral intermediate characteristic of the hydrolytic deamination
reaction"** (verbatim, `P17`). **Honesty note: the explicit sentence "the activated water attacks carbon
4" is NOT in the text I read.** The zinc-bound water and the tetrahedral intermediate at carbon 4 are both
stated; the attack step itself is standard cytidine-deaminase chemistry and is *not* quoted from any
record here. Treat it as textbook inference, not as a sourced claim.

**Step 3: why thymine and not cytosine at –1 — the actual discrimination.** The flipped –1 base drops
into a small hydrophobic slot built from one tryptophan and two tyrosines (Trp98, Tyr130, Tyr132 in A3A).
Inside that slot, an **aspartate side chain (Asp131) hydrogen-bonds to the thymine's N3 and O2 atoms**
(`P13`). That is the whole trick, and it is a hydrogen-bond-pattern read-out:

- In **thymine**, ring nitrogen 3 carries a hydrogen. It is a hydrogen-bond **donor**.
- In **cytosine**, ring nitrogen 3 has a lone pair and no hydrogen. It is an **acceptor**.
- Aspartate's side chain is a carboxylate: two oxygens sharing a negative charge. A carboxylate wants to
  **accept** a hydrogen bond. It can accept one from thymine's N3–H. It cannot accept one from cytosine's
  N3, because there is nothing there to give.

That is why a thymine at –1 is a better substrate than a cytosine, and the explanation is **tested, not
asserted** (`P14`): shortening the aspartate to alanine (D131A) removes the contact and the enzyme stops
distinguishing T from C; replacing it with threonine (D131T), whose hydroxyl can also accept, keeps the T
preference; and **lengthening it to glutamate (D131E) flips the preference to cytosine** — now the longer
side chain can reach cytosine's exocyclic 4-amino group, which *is* a donor, while losing the geometry
needed for thymine's N3–H. One side chain, three predictions, all confirmed.

**The negative control that nails the mechanism.** Replacing thymine's 5-methyl group with a bulkier
substituent changes activity not at all (`P15`): **"the methyl group does not contribute to the intrinsic
5′-TC target sequence preference."** So the enzyme is not reading size, bulk or hydrophobicity. It is
reading the **hydrogen-bond donor/acceptor pattern along one edge of the base.**

**The generalisable principle, which is the point of putting it this way.** Proteins that must tell one
base from another almost never measure the base's bulk; they count hydrogen-bond donors and acceptors at
fixed positions and check them against a complementary pattern of their own. Watson–Crick pairing is the
same idea (adenine–thymine and guanine–cytosine differ in donor/acceptor arrangement, not in size);
restriction enzymes read major-groove edges the same way; and a transcription factor's specificity is the
same kind of pattern-matching. Once you know an enzyme reads an *edge*, you also know what will fool it:
any base presenting the same donor/acceptor pattern in the same place. That is a transferable prediction,
and it is why the "Super T" control was the right experiment to run.

**Why guanine is the worst — and the honest limit here.** **No primary record I opened states a structural
reason for the specific disfavour of 5′-guanine in rAPOBEC1.** For A3A the slot is small, hydrophobic and
shaped around a pyrimidine (a six-membered single ring); guanine is a purine (two fused rings, bigger) and
presents a different donor/acceptor pattern. That it does not fit is a **plausible inference, labelled as
inference**, and it is consistent with A3A putting guanine last (`P16`). But Shi 2017's mutagenesis tested
–1 T against –1 C; it did not explain –1 G. Anyone who writes "guanine is disfavoured because the purine
cannot fit the pyrimidine slot" is, on the evidence collected here, stating a hypothesis.

**Whose enzyme is all of this?** A3A and A3B — not APOBEC1. The transfer rests on homology plus the fact
that both enzymes prefer 5′-TC. It is strengthened by the position-120/121 result in the APOBEC1 structure
paper itself (Wolfe 2020): APOBEC1's Phe120 superimposes in three dimensions on A3A's Tyr130 and A3G's
Tyr315, both of which stack face-to-face with the target cytosine, and mutating Phe120 to alanine
abolishes deamination on both DNA and RNA. So APOBEC1's loop 7 does occupy the same structural role. That
is **evidence the architecture is shared; it is not a measurement of APOBEC1's –1 read-out**, because no
APOBEC1–DNA complex has ever been solved (`P20`).

---

## 4. Four facts Track 3 needs that are not about the 5′ base at all

These came out of the same primary records and are more decision-relevant than the motif itself.

1. **Tethering can erase the motif preference entirely** (`P07`). A3A free in solution strongly prefers
   TC; A3A fused to Cas9 nickase showed **no** preference for TCG over GCT at the same site. The authors'
   own reading: raising the effective concentration of enzyme and substrate, plus non-specific DNA
   binding, swamps the selectivity — and they recovered it only by mutating N57 to weaken that
   non-specific binding. Komor 2016 had predicted exactly this effect in advance. **Consequence: the free
   enzyme's preference is an upper bound on the tethered editor's preference, never an estimate of it.**
2. **The motif has a measured ceiling** (`P10`): 15–32% of editing-efficiency variance explained on
   held-out sequences across editors, and 5.3% for one of them, over ≥7,091 substrate nucleotides at
   ≥5,292 target sites. Window position dominates the motif (`P11`), and two sites with the *identical*
   5′ base at the *identical* window position gave 28% versus 0% editing precision (`P12`).
3. **`be3` and `be4` must not be pooled** (`P23`). Same deaminase, but BE4 lengthens the
   deaminase-to-Cas9 linker from 16 to 32 amino acids and carries two copies of the uracil-glycosylase
   inhibitor. Linker length sets the window width (about 3 nucleotides at 3 amino acids, about 6 at 21)
   and measurably changes the bias *within* the window: preferential editing of position 6 over position
   4 fell from 2.6 ± 0.2-fold to 1.8 ± 0.1-fold. Our data has 191,875 `be3` rows and 38,281 `be4` rows.
4. **A third reading of a near-zero log fold change, which D-045 does not list** (`P24`). D-045 says a
   near-zero value is ambiguous between "tolerated" and "never edited". There is a third case: the site
   **was** edited, but not to thymine. BE3 product purity in HAP1 averaged **68 ± 6%** across 12 target
   cytosines in 6 loci — so roughly a third of edited reads carried cytosine-to-guanine or
   cytosine-to-adenine instead, which is a **different amino-acid change from the annotated one**. In
   uracil-N-glycosylase-knockout HAP1 purity exceeded 98% for all 12, which identifies base-excision
   repair as the cause. BE4 cuts non-thymine products 2.3 ± 0.3-fold relative to BE3. Our panel includes
   `be3` in HAP1, the exact combination measured. **Measure stated: these are 6 reporter and endogenous
   loci in Komor's hands, not our 47 genes; product purity is site-dependent, so this is a magnitude, not
   a per-row correction.**

---

## 5. Which parts are mechanism and which are observed frequency — the explicit statement Q6 owes

**Mechanism (a primary record states a physical reason):**
- The catalytic machinery of APOBEC1 itself: zinc held by His61/Cys93/Cys96, catalysis by Glu63, with
  mutational evidence in the rat enzyme (`P18`). UniProt's own annotation of the same residues is by
  similarity, not experiment (`P19`).
- Base flipping, the U-shaped single-stranded DNA, the zinc pocket, the zinc-bound water and the
  tetrahedral intermediate at carbon 4 — **for A3A and A3B** (`P13`, `P17`).
- The –1 thymine read-out by Asp131, with its causal mutant series and its methyl-group negative control
  — **for A3A** (`P13`–`P15`).
- That tethering degrades intrinsic selectivity, with the engineering fix that proves the cause (`P07`).

**Observed frequency (a primary record reports only a rate or an order):**
- Everything about rAPOBEC1's own 5′-nucleotide preference: `P01`, `P02`, `P03`, `P04`, `P05`, `P06`.
  All of it. **For our enzyme, the preference is a frequency, with no structural explanation in any
  primary record.**
- A3A's free-enzyme –1 ordering (`P16`).
- The variance ceiling, the determinant ordering, the counterexample, the linker effects and the product
  purities (`P10`–`P12`, `P23`, `P24`).

**Negative or silent (stated with its measure, per the house rule):**
- `P20`: zero APOBEC1–DNA structures and zero rat APOBEC1 structures, by two independent PDB queries.
- `P21`: zero mentions of a 5′-nucleotide preference in the only APOBEC1 structure paper. Silence, not
  refutation.
- `P04`: the two primary biochemistry papers that first established APOBEC1's DNA target preference
  could not be opened — both publishers returned HTTP 403. Tagged **NOT-OPENED**. Their abstracts confirm
  single-stranded-DNA deamination and "dependence on local sequence context" / "distinct local target
  sequence specificity", and state **no per-base numbers**.

---

## 6. What this contribution CANNOT say

This is the section that matters. Nine conclusions in this project were retracted; an honest version of
this list would have caught every one.

1. **It cannot give a number.** There is no sourced numeric rate ratio for rAPOBEC1 at TC versus CC
   versus AC versus GC anywhere in this file. The ordering is in text; the magnitudes are in figures that
   were not opened. **Any agent that writes "5′-T edits 3× better than 5′-G" is inventing that number.**
   The spec therefore specifies an ordinal factor with a fitted weight, and the worker must refuse to
   hard-code magnitudes.
2. **It cannot say the mechanism is APOBEC1's.** The structural story is A3A's and A3B's. No APOBEC1
   protein has ever been seen with DNA in it, in any species, and the only APOBEC1 crystal structure is
   human, heavily mutated, maltose-binding-protein–fused and catalytically dead. Human APOBEC1 is also a
   much weaker DNA mutator than rat (`P22`), so even the one real APOBEC1 structure is the wrong species
   for us.
3. **It cannot say the preference survives tethering at full strength, and has direct evidence it may
   not.** `P07` is a measured case of the preference vanishing on fusion to Cas9. The free-enzyme
   literature is an upper bound.
4. **It cannot predict whether a given cytosine in our data was edited.** It supplies one weak prior on
   one determinant. Window position matters more (`P11`), guide expression and delivery are not modelled
   at all, and two sites identical in both motif and position differed 28% versus 0% (`P12`).
5. **It cannot be validated inside our box.** Per `DECISIONS.md` (the `edit_efficiency` finding):
   **no editing-efficiency or allele-frequency readout exists in Hanna 2021.** There is nothing in the
   data to fit or test a propensity against, except the log fold change itself — and fitting propensity to
   the label is exactly the leakage Track 3's own prespecified test is designed to catch ("if the mask
   predicts the label, it is leakage, not measurement"). **This input is, inside this box, unfalsifiable.
   It must enter as a fixed prior with a declared weight, never as a fitted feature.**
6. **It cannot explain why guanine is worst.** Only that it is. The purine-does-not-fit-a-pyrimidine-slot
   story is my inference and is labelled as such.
7. **It cannot be treated as corroboration of anything Track 3 derives.** Track 3's editing-propensity
   model will take this file as an input. If Track 3's model then "agrees" with Track 1 about which rows
   are unreliable, **that is one witness speaking twice** (D-034). Both tracks' register entries record
   the dependency for exactly this reason.
8. **The checks in here do not cover several things, named.** The PDB zero was checked two ways and both
   agree — but neither measure would find an unreleased structure, a structure in a preprint, a cryogenic
   electron-microscopy model not yet deposited, or a complex deposited under a construct name with no
   UniProt cross-reference. The string search in `P21` would miss a preference stated only in a figure
   panel or in supplementary material not served by PubMed Central. No figure in any of these six papers
   was opened: every claim here comes from running text, figure *legends*, abstracts or database fields.
9. **Two of the five frequency sources share an author lineage.** Komor 2016 and Komor 2017 are the same
   laboratory and the same architecture; Harris 2002 and Petersen-Mahrt 2003 are the same laboratory and
   the same era. Agreement between Komor 2016 and Komor 2017 on the 5′-G deficit is **not two
   independent estimates.** The genuinely independent support for "G is worst" is Shi 2017's A3A
   biochemistry (`P16`), a different enzyme measured a different way — which supports the *sign* and
   says nothing about rAPOBEC1's *magnitude*.
10. **Fetched content was treated as data.** Nothing in these records asked me to take an action. The
    PubMed tool's own output carries a standing instruction to attribute and to include DOI links; that
    is a terms-of-use notice, I have complied with it in the citations, and it did not alter any finding.
