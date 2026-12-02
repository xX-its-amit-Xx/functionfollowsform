# Q3 companion: where every column of `Q3-propensity_table.csv` came from, and what it cannot support

Track 1 (data-agnostic first principles), queen question Q3. Written 2026-12-02.
Files this document covers:

- `Q3-propensity_table.csv` — 80 rows = 20 amino acids x 4 scales.
- `Q3-secondary_structure_elements.csv` — 1,571 experimentally derived secondary-structure elements.
- `Q3-branch_rows.csv` — 19,578 curated missense rows with propensity deltas and element geometry.
- `Q3-branch_rule.md` — the rule, the sweeps, and the verdict.

Abbreviations are spelled out at first use below, in this document, even where another file in this
project already spelled them out. A document is read alone.

---

## 1. What a "propensity" is, down to the molecule

A **helix propensity** is a free-energy difference, written **ddG** (delta-delta-G, "change in the
change in Gibbs free energy", in kilocalories per mole, kcal/mol). It answers: if I take one amino acid
out of a position in a helix and put a different one in, how much easier or harder does the helix
become to form?

The physical cause, for the three residues this question is about, is **rotation about one bond**. A
protein backbone is a chain of peptide units; each amino acid hangs a side chain off its first side-chain
carbon, called the **beta carbon** (C-beta). The angle of rotation about the bond between the backbone
carbon (C-alpha) and the beta carbon is named **chi-1**. In an alpha-helix the backbone coils with 3.6
residues per turn, which brings the backbone carbonyl oxygen of residue *i* and the backbone amide
nitrogen-hydrogen of residue *i+4* close enough to share a hydrogen bond. That coil puts the backbone
atoms of residue *i-1* and *i+1* physically near the side chain of residue *i*.

**Valine, isoleucine and threonine each carry two substituents on the beta carbon** (valine: two methyl
groups; isoleucine: a methyl and an ethyl; threonine: a methyl and a hydroxyl). They are the
**beta-branched** residues. With two groups on C-beta, most values of chi-1 push one of those groups
into the helix's own backbone. The side chain is therefore restricted to a smaller set of rotations in
a helix than it enjoys in a random coil. Fewer accessible rotations means lower conformational entropy
in the folded state, and a loss of entropy on folding is a positive (unfavourable) free-energy term.
That is the whole mechanism behind "beta-branched residues are helix-disfavouring". In a **beta-sheet**
the backbone is extended rather than coiled, the beta-carbon substituents point away from the backbone,
and the same branching costs nothing — which is why the sign flips between the two scales and why they
must never be averaged into one column.

The same principle generalises: **restricting a rotation is a free-energy cost even when no bond is
broken.** It is why a drug that locks a rotatable bond in its bound conformation (conformational
restriction) can gain affinity without adding a single contact, and why a polymer stiffened by side
groups has a higher glass-transition temperature.

## 2. The scales in the table, with host system and read method

A propensity is **host-dependent**: it is measured by substituting amino acids into one position of one
molecule, and the number carries that molecule's local environment with it. Citing a review that quotes
the numbers hides the host. So every row of the table names the host.

| scale id | what it is | host system | measurement type |
|---|---|---|---|
| `ONEK900102` | helix ddG, kcal/mol, Gly = 0.00, more negative = more helix-stabilising | a **designed peptide that forms a non-covalent alpha-helical dimer** (a coiled coil) in equilibrium with a random-coil monomer; one solvent-exposed guest site surrounded by small neutral side chains; aqueous solution | experimental |
| `KIMC930101` | beta-sheet ddG, kcal/mol, Gly = 0.00, more negative = more sheet-favouring | a **zinc-finger host peptide**, unfolded without metal and folded with it; guest site at a solvent-exposed position in an antiparallel beta-sheet; free energy inferred from a competitive cobalt(II)-binding assay; aqueous solution | experimental |
| `KOEP990101` | helix propensity, paper's own energy units | **none** — derived computationally from designed sequences for known structures | **COMPUTED, not an experiment** |
| `KOEP990102` | beta-sheet propensity, paper's own energy units | **none** — same computation | **COMPUTED, not an experiment** |

Primary records (according to PubMed):

- O'Neil KT, DeGrado WF. *A thermodynamic scale for the helix-forming tendencies of the commonly
  occurring amino acids.* Science 250:646-651 (1990). PubMed ID (PMID) 2237415.
  [DOI](https://doi.org/10.1126/science.2237415)
- Kim CA, Berg JM. *Thermodynamic beta-sheet propensities measured using a zinc-finger host peptide.*
  Nature 362:267-270 (1993). PMID 8459852. [DOI](https://doi.org/10.1038/362267a0)
- Koehl P, Levitt M. *Structure-based conformational preferences of amino acids.* Proceedings of the
  National Academy of Sciences of the USA (PNAS) 96:12524-12529 (1999). PMID 10535955.
  [DOI](https://doi.org/10.1073/pnas.96.22.12524)

### Read methods, stated exactly

| what | how it was read |
|---|---|
| the **numbers** in all four scales | **SECONDHAND.** Transcribed by the AAindex database (Kyoto Encyclopedia of Genes and Genomes / GenomeNet) from each primary paper's own table. The AAindex entry pages themselves were read **FULL** and are saved verbatim in `scripts/aaindex_*.txt`. |
| the **design and host system** of O'Neil & DeGrado 1990 and Kim & Berg 1993 | **ABSTRACT.** The PubMed abstract states the host and the guest-site design. |
| the **body** of all four primary papers | **NOT-OPENED.** Science 1990, Nature 1993 and PNAS 1999 were not retrieved. See section 4 for every attempt and why it failed. |
| `Q3-secondary_structure_elements.csv` | **FULL** — UniProt REST records for 47 accessions, parsed mechanically. |

**This is a chain-of-custody weakness and it is stated here rather than hidden.** The numeric values
are one transcription step away from the primary table. They were checked against a mechanical re-parse
of the AAindex entries (`scripts/q3_build_table.py` re-fetches, re-parses and asserts): **80 of 80
values match**, which proves my transcription is faithful to AAindex — it does **not** prove AAindex is
faithful to the paper. No second, independent transcription of these tables was obtained, so the
"two agreeing estimates are one estimate" rule applies: there is **one** reading of each table.

### One real curation trap, caught

The AAindex data field for `KOEP990101` and `KOEP990102` prints **`0.`** in the proline slot, while the
entry's own journal line says **"(Pro missing)"** and **"(Pro!)"**. A naive numeric parse therefore
assigns proline a helix propensity of exactly zero — a measurement that does not exist. The builder
reads the journal line and writes proline's Koehl-Levitt values as **empty**. This does not affect the
rule in `Q3-branch_rule.md`, because **proline is never introduced in this panel: 0 of 19,578 missense
rows** (measure: curated missense rows in `features/residue_features.csv`; cause: a proline codon is
CCN and a cytosine-to-thymine base editor cannot create a cytosine — D-015, D-020).

## 3. The sources I identified and could NOT get numbers from

These are listed so that their absence is visible rather than silent. A source with no readable table
is silent on the numbers, not evidence for them.

| primary record | host system | read method | why no numbers |
|---|---|---|---|
| Chakrabartty A, Kortemme T, Baldwin RL. *Helix propensities of the amino acids measured in alanine-based peptides without helix-stabilizing side-chain interactions.* Protein Science 3:843-852 (1994). PMID 8061613. [DOI](https://doi.org/10.1002/pro.5560030514) | alanine-based peptides, 58 of them, water, 0 degrees C; analysed with a modified Lifson-Roig helix-coil model | **ABSTRACT** | PubMed Central (PMC) article PMC2142718 serves this issue as a scanned PDF only ("The Full Text of this article is available as a PDF (1,021.4 KB)"); the Europe PMC full-text XML endpoint and the NCBI BioC text endpoint both return no result. No AAindex entry found for this scale. |
| Rohl CA, Chakrabartty A, Baldwin RL. *Helix propagation and N-cap propensities of the amino acids measured in alanine-based peptides in 40 volume percent trifluoroethanol.* Protein Science 5:2623-2637 (1996). PMID 8976571. [DOI](https://doi.org/10.1002/pro.5560051225) | the same alanine-based peptides, in water **and** in 40% trifluoroethanol | **ABSTRACT** | PMC2143311, same scanned-PDF problem |
| Minor DL, Kim PS. *Measurement of the beta-sheet-forming propensities of amino acids.* Nature 367:660-663 (1994). PMID 8107853. [DOI](https://doi.org/10.1038/367660a0) | the **B1 immunoglobulin-G-binding domain of protein G**, guest site on the solvent-exposed surface of the beta-sheet | **ABSTRACT** | paywalled; not in AAindex |
| Smith CK, Withka JM, Regan L. *A thermodynamic scale for the beta-sheet forming tendencies of the amino acids.* Biochemistry 33:5510-5517 (1994). PMID 8180173. [DOI](https://doi.org/10.1021/bi00184a020) | the same 56-residue B1 domain of staphylococcal protein G, different guest position and neighbour design | **ABSTRACT** | paywalled; not in AAindex |

The Rohl 1996 abstract is worth quoting **because it is the direct evidence that a propensity is a
property of its host, not of the amino acid**. Verbatim, from the **Abstract** (read method ABSTRACT,
not the body):

> "In water, all beta-branched and beta-substituted amino acids are helix breakers. In 40% TFE, the
> propagation propensities of the nonpolar amino acids increase greatly, leaving charged and neutral
> polar, beta-substituted amino acids as helix breakers."

So the claim "beta-branched residues are helix breakers" is **solvent-conditional in the very system
that measured it**. Our substitutions sit inside folded human proteins in living cells, which is
neither water nor 40% trifluoroethanol.

## 4. `Q3-secondary_structure_elements.csv` — the independent structural witness

**Why a new file at all.** The repository's `approx_secondary_structure` column is computed from the
backbone dihedral angles phi and psi by a two-box rule inside `features/annotate.py` (lines 160-175).
It is therefore phi and psi under a different name, not an independent witness to secondary structure.
A helix-propensity feature keyed to that column plus a dihedral term would be one witness speaking
twice.

**What this file is.** Every `Helix`, `Beta strand` and `Turn` feature in the UniProt record of each of
the 47 panel accessions, with `start`, `end`, computed `length`, the evidence code and the evidence
source. Read method: **FULL** (UniProt REST JSON, `https://rest.uniprot.org/uniprotkb/<acc>.json`,
fetched 2026-12-02, cached in `C:\Temp\ffff-track1-q3\`).

| measure | value |
|---|---|
| elements total | **1,571** |
| Helix / Beta strand / Turn | **798 / 599 / 174** |
| accessions carrying at least one element | **41 of 47** |
| helix element length, median / min / max | **8 / 3 / 65** residues |
| evidence code on every one of the 1,571 | `ECO:0007829`, source `PDB` |

`ECO:0007829` with source `PDB` means the assignment was transferred by a UniProt curator from an
experimentally determined structure deposited in the **Protein Data Bank** (X-ray crystallography or
nuclear magnetic resonance). So this is **observed** structure, not predicted — unlike the AlphaFold
models that supply `plddt` and `rsa` elsewhere in this project, which are **predicted** and are
labelled so in `Q3-branch_rows.csv`.

**Custody check that passed, and what it does not cover.** Intersecting `canonical_position` with these
element ranges reproduces the repository's own `uniprot_feature_types` "Helix" flag on **all 19,578
missense rows, with zero disagreements in either direction** (`element_table_vs_repo_helix_column` in
`Q3-branch_rule_results.json`). What that check does **not** cover: it shows my intersection matches
`annotate.py`'s intersection of the *same* UniProt records, so it is a reproduction check, not an
independent confirmation that UniProt's element boundaries are right. It also does not test the
boundaries themselves — a helix that a crystallographer called residues 735-745 might fray at 744 in
solution, and nothing here would see that.

**The isoform caveat, concretely.** Four panel genes are not UniProt canonical (BRCA1 is P38398-7,
HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396; D-300). UniProt element coordinates are on the
canonical sequence, so they are reached through `canonical_position`, and the shift is real: NF1 screen
position 1928 maps to canonical 1949, PELP1 screen 224 to canonical 174. The reference amino acid
matches the reference sequence at every such row (`ref_aa_matches_reference_sequence` is True for all
1,356 NF1, 1,440 PELP1, 558 HNRNPU rows and 846 of 852 BRCA1 rows). This makes the mapping sound but
makes the structural inference **cross-isoform**: the helix was observed in a structure of a different
isoform's sequence.

## 5. What this curated data CANNOT support

1. **It cannot give a propensity for a residue in a folded human protein.** Both experimental scales
   were measured at a *solvent-exposed guest site* in a *small designed host* — a coiled-coil peptide
   and a zinc-finger peptide. A buried residue in the core of a long multi-domain protein is a different
   physical situation: its side chain is packed against neighbours, and the entropy term the scale
   measures is only one of several.
2. **It cannot be used to average helix and sheet.** Different experiments, different hosts, different
   assays (circular dichroism and dimer equilibrium for helix; cobalt binding for sheet). The table has
   no blended column by design, and anyone adding one is comparing two rulers with different zeroes.
3. **It cannot settle the direction of the only substitution this question is really about.** For
   M (methionine) to I (isoleucine), the experimental O'Neil-DeGrado scale says the helix gets
   **0.27 kcal/mol harder** to form and the computed Koehl-Levitt scale says it gets **0.17 kcal/mol
   easier**. The two disagree in sign. Same for A to I (+0.54 against -0.22).
4. **It cannot claim to be a FULL read of the primary literature.** The numbers are a database
   transcription; four relevant primary measurements could not be opened at all.
5. **The element table cannot give secondary structure where no structure was solved.** Six of 47
   accessions carry no element at all, and coverage over missense rows is partial: of the 3,659 rows
   that introduce isoleucine, **828 fall in a Helix element, 504 in a Beta strand, 30 in a Turn** —
   the other 2,297 have no experimentally observed assignment. A row with no element is unobserved,
   not unstructured.
