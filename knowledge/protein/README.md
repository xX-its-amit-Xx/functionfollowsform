# Protein prior knowledge: BRCA1 and BRCA2

Machine-readable **prior** structural and functional biology for BRCA1 and BRCA2, plus a
gene-independent encoding of substitution chemistry. Built so that an agent predicting
whether a missense substitution damages the protein already knows where in the protein the
residue sits and what the substitution does chemically.

Everything here is knowledge a structural biologist had **before** any mutational fitness
screen was run. See [Anti-leakage](#anti-leakage) for what was deliberately excluded and why.

## Files

| File | What it is |
| --- | --- |
| `brca1.json` | BRCA1 (UniProt P38398-1, 1863 aa): domain map, structured/disordered regions, critical residues, motifs |
| `brca2.json` | BRCA2 (UniProt P51587-1, 3418 aa): same schema |
| `substitution_chemistry.json` | Gene-independent: BLOSUM62, Grantham distances, per-residue properties, damage mechanisms |
| `brca1_alphafold_plddt.json` | Per-residue AlphaFold pLDDT for BRCA1, 1863 floats, index 0 = residue 1. **No BRCA2 equivalent exists**, see [Honest gaps](#honest-gaps) |
| `sequences/P38398.fasta`, `sequences/P51587.fasta` | The canonical sequences the files are numbered against, so a consumer can look up a wild-type residue and `verify.py` can run offline |
| `verify.py` | Self-check. Run it; exit status 0 means every assertion passed |

### Verify

```
$ python3 knowledge/protein/verify.py
...
TOTAL: 420 cited claims across the two gene files, plus 9 damage mechanisms
TOTAL: 63 distinct source entries across all three files
362 assertions run, 0 failed
```

It checks declared length against the shipped sequence and its UniProt CRC64, that every
range lies inside `1..length`, that domains and regions tile the protein exactly with no
gaps and no overlaps, that a lookup of **every** position returns exactly one element, that
every `critical_residues` wild-type identity matches the sequence, and that every citation
key resolves. For `substitution_chemistry.json` it checks the matrices are complete and
symmetric and match published anchor values.

The duplicate-position check earned its place: it caught three BRCA1 positions recorded
twice (the patch-3 residues that are also the isologous-dimer patch), which are now one row
each carrying both roles.

## Schema

Residue numbering is **1-based on the canonical isoform**, which each file states along with
its length and CRC64 checksum. Both lengths were confirmed against UniProt rather than
assumed: BRCA1 is 1863 aa and BRCA2 is 3418 aa.

```
{
  "gene": "BRCA1", "uniprot": "P38398",
  "isoform": "P38398-1 (canonical, UniProt sequence version 2, CRC64 ...)",
  "length": 1863,
  "anti_leakage_statement": "...",
  "sources": { "<key>": "<full citation>" },
  "domains":  [ {start, end, name, fold, function, partner, tolerance, why, citation,
                 evidence, alphafold?} ],
  "regions":  [ {start, end, name, fold, tolerance, why, citation, alphafold?} ],
  "critical_residues": [ {position, wt, role, severity, why, citation, evidence_type,
                          rsa_*?} ],
  "motifs":   [ {start, end, name, kind, note, citation} ],
  "functional_annotations": [ {start, end, name, citation} ],
  "notes": [ ... ]
}
```

### Extensions to the requested schema, and why

- **`domains` + `regions` tile the protein exactly.** Every position in `1..length` is covered
  by exactly one of them, so a lookup never returns silence and never returns two answers.
  `domains` holds folded or binding-competent modules; `regions` holds everything else.
- **`motifs` and `functional_annotations` are deliberately overlapping** and are excluded
  from the tiling check. A nuclear-localisation signal sits inside a disordered region and a
  partner-binding region spans several tiles; forcing those into the tiling would mean
  either losing them or inventing overlaps. They are additive annotations on top of the
  tiling.
- **`fold` takes a third value, `disorder_to_order`.** Several of the most functionally
  important elements in both proteins (the BRCA1 PALB2 coiled coil, the BRCA2 BRC repeats,
  TR2, the PALB2-binding and DMC1-binding motifs) are unstructured when free and fold only
  on binding. Calling them `structured` would wrongly predict that a substitution unfolds
  something; calling them `disordered` would wrongly predict tolerance. The distinction
  matters for prediction, so it is in the data.
- **`severity` on critical residues** (`low` | `moderate` | `high`) alongside `tolerance` on
  ranges, because the two answer different questions.
- **`evidence_type`** on every critical residue: `structural` (from coordinates or a
  structural description), `mutagenesis_biochem` (site-directed mutagenesis in a structure or
  biochemistry paper, probing a mechanism), or `computed_from_PDB` (our own geometric
  computation on deposited coordinates). This lets a consumer down-weight whichever class it
  distrusts.
- **`alphafold`** on BRCA1 ranges: mean pLDDT, percent of residues at or above 70, percent
  below 50. This is the most useful variant-agnostic positional signal available and it is
  cheap to carry.
- **`rsa_1JM7_monomer` / `rsa_8RS8`** on BRCA1 critical residues and relative accessibility
  in BRCA2's `why` text: our computed relative solvent accessibility, so burial is a number
  rather than an adjective.
- **Grantham distances** in `substitution_chemistry.json`, beyond the requested BLOSUM62.
  BLOSUM62 is evolutionary and partly reflects mutational opportunity; Grantham is purely
  physicochemical. Where they disagree, the position is informative.

`tolerance` and `severity` are **coarse ordinal priors, not measurements**. They are
judgements from structure and architecture. They must not be read as calibrated
probabilities, and nothing in them was fitted to any outcome.

## The headline fact, for both genes

Both proteins are **mostly not folded**, and that dominates everything else.

- **BRCA1** is folded in two places, the RING (1-109) and the tandem BRCT module
  (1646-1859), plus one short helix that folds only on binding PALB2 (1391-1424). That is
  about 14% of 1863 residues. AlphaFold agrees quantitatively: the only runs of 10 or more
  residues at pLDDT ≥ 70 are 7-54, 59-100, 1392-1419, 1649-1799, 1803-1816 and 1819-1859.
  The central region 170-1640 has a mean pLDDT of 31.8 with 96.5% of residues below 50 and,
  excluding the coiled coil, **not one residue reaching 70**. DisProt curates 100-1649 as
  experimentally disordered from NMR, circular dichroism and limited proteolysis.
- **BRCA2** is folded in the DNA-binding domain (2479-3185: helical domain, OB1, OB2, Tower,
  OB3). Everything else is short motifs in long spacers with no experimental structure in
  any species.

So for these two proteins **where a residue sits explains more than what it was changed to**.
A substitution in a 776-residue disordered linker is usually tolerated; one in a buried
BRCT core position or on a zinc ligand usually is not.

## Sources

Fetched 2026-12-01. Primary structure papers were preferred over reviews, and load-bearing
facts were checked against two independent sources.

**Databases:** UniProt (P38398, P51587, and P97929 for mouse Brca2), InterPro with its member
databases Pfam, PROSITE, SMART, CDD, CATH-Gene3D and SUPERFAMILY, the PDB via RCSB, MobiDB,
DisProt, AlphaFold DB, and the NCBI BLAST matrix distribution for BLOSUM62.

**BRCA1 structure and biochemistry:** Brzovic 2001 *Nat Struct Biol* (RING/BARD1, 1JM7),
Brzovic 2001 *JBC* and Brzovic 2003 *PNAS* (E2 interface), Meza 1999 *JBC* (minimal stable
RING), Stewart 2017 *Protein Sci*, Witus 2021 *NSMB* (7JZV) and Hu 2021 *Nature* (7LYB)
(nucleosome), Witus 2023 *EMBO J*, Williams 2001 *Nat Struct Biol* (BRCT, 1JNX), Shiozaki
2004 *Mol Cell* (1T29), Clapperton 2004 *NSMB* (1T15), Williams 2004 *NSMB* (1T2V), Williams
2003 *JBC* and Varma 2005 *Biochemistry* (M1775), Campbell 2010 *Structure*, Wu 2015 *Prog
Biophys Mol Biol*, Wu 2016 *Mol Cell* (4Y18), Dong 2025 *Nat Commun* (8RS8, RIF1), Yu 2003
*Science*, Mark 2005 *JMB* (central disorder), Song 2018 *Biochemistry* and PDB 7K3S
(coiled coil), Sy 2009 *PNAS*, Chen 1996 *JBC* (NLS), Gatei 2001 *JBC* (phosphosites),
Naseem 2006 *Biochem J*, Paull 2001 *PNAS*, Clark 2012 *CSBJ*.

**BRCA2 structure and biochemistry:** Yang 2002 *Science* (DBD, 1MIU/1MJE/1IYJ), Oliver 2009
*EMBO Rep* (PALB2, 3EU7), Pellegrini 2002 *Nature* (BRC4/RAD51, 1N0W), Rajendra 2010 *NAR*
(BRC modules), Lindenburg 2021 *PNAS* (BRC affinities), Appleby 2023 *Nat Commun*
(TR2/RAD51, 8PBC/8PBD), Miron 2024 *NAR* (8QQE) and Dunce 2024 *Nat Commun* (8R2G) (DMC1),
Ghouil 2021 *Nat Commun* (7BDX) and Pendlebury 2021 *NSMB* (7LDG) (HSF2BP), Jeyasekharan
2013 *NSMB* (NES/DSS1), Spain 1999 *PNAS* (NLS), Ehlen 2020 *Nat Commun* (6GY2, PLK1).

**Substitution chemistry:** Henikoff & Henikoff 1992 (BLOSUM62), Grantham 1974, Zamyatnin
1972 (volumes), Kyte & Doolittle 1982 (hydropathy), Pace & Scholtz 1998 (helix propensity),
MacArthur & Thornton 1991 (proline), Ramachandran 1963 (glycine), Isom 2011 (buried charge),
Thornton 1981 (disulfides), Auld 2001 (zinc), Tien 2013 (maximum solvent accessibility),
Tokuriki 2007 (stability effects), Vacic 2012 (disorder tolerance).

Full citations with DOIs and PMIDs are in each file's `sources` map. `verify.py` confirms
every citation key resolves. Some declared sources are referenced from `notes` or `why`
prose rather than by a key; `verify.py` lists those separately so nothing is hidden.

## What we computed ourselves

Rather than trusting prose summaries, several load-bearing facts were computed directly from
deposited coordinates. These carry `evidence_type: "computed_from_PDB"` or a
`computed_*` citation key.

- **BRCA1 zinc coordination** from 1JM7: site I is C24/C27/C44/C47, site II is
  C39/H41/C61/C64, at 2.39-2.45 Å. Independently re-derived from the C3HC4 sequence spacing
  and from 7LYB and 7JZV, with identical assignments.
- **BRCA1-BARD1 interface** from 1JM7, 4.0 Å cutoff.
- **BRCA1 BRCT phosphopeptide pocket** from 1T29 *and* 1T15 independently. Both give the
  same phosphate triad (S1655 side chain 2.55/2.68 Å, G1656 backbone amide 2.76/2.69 Å,
  K1702 side chain 2.92/2.77 Å) and the same +3 phenylalanine pocket.
- **Relative solvent accessibility** by Shrake-Rupley for BRCA1's RING (1JM7, isolated chain,
  so BARD1-interface residues correctly read as exposed) and tandem BRCT (8RS8 at 1.31 Å),
  and for the BRCA2 DBD (1MIU).
- **AlphaFold pLDDT** per residue for BRCA1, after verifying the model's sequence matches
  P38398-1 at all 1863 positions.
- **Mouse-to-human BRCA2 mapping** by Needleman-Wunsch alignment (see below).

A second agent independently reproduced the zinc assignments, the RSA values and the
mouse-to-human alignment, and the results agreed.

## Numbering traps we hit

These are the errors most likely to propagate silently into a file like this. All were
caught and are recorded in each file's `notes`.

1. **The BRCA2 DNA-binding domain structure is mouse, and its numbers are mouse numbers.**
   Yang et al. 2002 (1MIU, 1MJE) is mouse Brca2; 1IYJ is rat. We proved it: 1MJE chain A is
   96.3% identical to mouse P97929 at identical positions and 4.2% identical to human
   P51587. The mouse-to-human offset across the DBD is **+79 to +82 and is not constant**,
   so arithmetic conversion with a single offset is wrong by up to two residues. Every
   transfer here went through an explicit alignment, and only positions where the mouse and
   human residues are identical were transferred; the rest were dropped rather than guessed.
   The mapping cross-validates: UniProt independently annotates human W2725 as disrupting the
   DSS1 interaction, from a separate human study, and our alignment places the mouse
   structure's DSS1-contacting tryptophan exactly there.
2. **PDB 1MIZ is not a BRCA2 structure.** It is an integrin β3-talin chimera. It is widely
   miscited as the BRCA2 DBD, including in reviews. Nothing here comes from it.
3. **PDB 1MJE is Tower-truncated.** Mouse 2793-2879 (human 2872-2959) was deleted, which is
   why it still shows ssDNA binding: the ssDNA site does not need the Tower tip. The
   Tower-containing structure is 1MIU.
4. **BRCA1 position 1411 is methionine, not leucine.** A commonly repeated "L1411" in the
   PALB2 coiled coil does not exist.
5. **The S404/S406 phosphosites in the BRCT-ABRAXAS1 work belong to ABRAXAS1, not BRCA1.**
   BRCA1 position 404 is glutamate.
6. **PDB 1T29 and 1T15 are frequently swapped.** 1T29 is Shiozaki 2004 *Mol Cell* at 2.30 Å;
   1T15 is Clapperton 2004 *NSMB* at 1.85 Å. And 8RS8 is a RIF1 complex, not another BACH1 one.
7. **Pfam PF12820 at BRCA1 345-508** is called "Serine-rich domain associated with BRCT" and
   some tools hand it over as a domain. It has no structural representative, ~15% serine
   content, and a mean pLDDT of 32.3 with no residue reaching 70. It is low-complexity, not a
   fold, and is **not** recorded as structured.
8. **PDB 7K3S, the only BRCA1 coiled-coil structure, is mouse** and its RCSB primary citation
   still reads "To Be Published". Mapping is human = mouse + 44, verified by alignment.

## Disagreements between sources

Recorded in the files rather than silently resolved.

- **BRCA2 Tower extent.** Pfam PF09121, SMART SM01341 and InterPro IPR015205 give 2831-2872
  (42 residues); SUPERFAMILY SSF81878, SCOP 81879 and CATH 6.10.70.10 give ~137 residues
  (2831-2967). We record **2831-2967**: three independent structure-based classifications
  agree, and the depositors' own helix records in 1MIU place helices across the whole span,
  including the helix-turn-helix tip at human 2891-2910, well beyond 2872. The 42-residue
  range is an HMM core, not the domain.
- **BRCA2 BRC repeat count.** InterPro/PROSITE give eight 35-residue repeats; Pfam PF00634
  gives seven narrower ones and misses BRC6 (1837-1871) entirely. We use the eight.
- **BRCA2 DSS1 interface extent.** A review says DSS1 contacts the helical domain, OB1 and
  OB2. Our own 4.0 Å computation on both 1MIU and 1MJE finds contacts only in the helical
  domain and OB1, the most C-terminal at about human 2807. We record the structure-derived
  answer and flag the discrepancy.
- **Dunce & Davies 2024 internal inconsistency.** Results give the exon-27 PhePP motif as
  F3298/P3300/P3301; Methods name F3308A/P3310A/P3311A, a consistent +10 offset. Only the
  Results numbering matches P51587, and Appleby 2023 independently confirms F3298. We encode
  the Results numbering.
- **BRCA1 R1835.** Our contact computation, run twice independently, finds R1835 stacking
  against the +3 phenylalanine at 3.77-3.97 Å in all three peptide complexes, closer than
  F1704 or L1839, yet it is in neither published pocket list. Recorded at moderate severity
  with the disagreement flagged, rather than silently adopted or dropped.
- **Which BRCA1 BRCT repeat owns the +3 pocket.** One source calls it "a deep hydrophobic
  pocket in the BRCT2 domain created by L1701, F1704, N1774, M1775 and L1839", which is
  internally inconsistent because L1701 and F1704 are in BRCT-N helix α2. We follow the
  description of the pocket as spanning the inter-repeat interface, and add V1741 from the
  linker.
- **BRCA1 nucleosome contacts.** 7JZV gives K38, K55, K70, R71, S72, L73; 7LYB gives K56,
  G57, T69, R71, S72. Only R71 and S72 are common. We encode R71 (high) and S72 (moderate)
  and omit the structure-specific ones.
- **BRCA1 SCD boundaries.** Primary source 1241-1530; a widely cited review 1280-1524. We
  record the primary and flag the review.
- **BRCA1 BRCT start.** 1642 (UniProt/PROSITE), 1644 (SMART), 1645 (Pfam), 1650 (CDD),
  1646 observed, 1608 (SUPERFAMILY signature). We use the structurally observed 1646-1859
  and treat 1608-1645 as disordered.
- **BRCA1 DNA-binding region.** Four mutually inconsistent answers exist. We do **not**
  assert the frequently quoted 452-1079: the primary source's abstract supports only "a
  domain in the center of the Brca1 polypeptide", and those endpoints are in a figure we
  could not retrieve. All alternatives are recorded as `functional_annotations` without
  picking one.
- **Is BRCA1 I26A ligase-dead?** Brzovic 2003 says yes with UbcH5c; Stewart 2017 says it is
  not ligase-dead with all E2s. Both recorded. I26 is unambiguously the central E2 contact;
  the completeness of the loss is E2-dependent.
- **Grantham distances** recomputed from the published formula agree with 12 published anchor
  distances to within 1 unit (9 exact), the residual being rounding in Grantham's own table.
  Our Cys-Trp maximum is 214 against a published 215. Recorded rather than forced.

## Honest gaps

Where we do not know, the files say `unknown` or say so in `notes`. We did not guess.

- **There is no experimental structure of the human BRCA2 DNA-binding domain**, and **no
  AlphaFold DB model of human BRCA2 at all** — AlphaFold DB excludes sequences over 2700
  residues and BRCA2 is 3418. Any pLDDT value quoted for BRCA2 is quoting something that does
  not exist. Every BRCA2 DBD residue number here is inferred from the mouse orthologue.
- **No proline helix-propensity value.** Pace & Scholtz 1998's abstract lists 19 residues and
  explicitly excludes proline, and PMC serves only the abstract for that article. Rather than
  record the widely repeated 3.16 unverified, the field is `null` and proline's effect is
  encoded as a flag with its own citation.
- **Mouse-to-human transfer in the BRCA2 DBD is only as good as the alignment.** Mouse and
  human are 77.9% identical over the observed DBD, so roughly one position in five differs.
  Positions where they differ were dropped.
- **Exon 11 of BRCA2 is weaker evidence than usually claimed.** No experimental structure
  covers any of it except the eight short BRC motifs, but disorder predictors disagree
  sharply (1.1% to 39.9% disorder content) and MobiDB-lite, the consensus predictor, assigns
  almost no disorder inside exon 11. We mark these regions disordered with high tolerance on
  the basis of absence of any structure plus the motif-in-spacer architecture, and record
  that positive experimental evidence for linker disorder was not found.
- **The "few small, mildly protease-resistant regions" in BRCA1's central region** are the
  only candidates for residual structure there, and their exact ranges were not obtainable.
  BRCA1 340-554 is the strongest such candidate and is unresolved.
- **No conservation or ortholog analysis** was attempted; it would be a sensible addition.

## Anti-leakage

This directory encodes **prior** knowledge. It contains **no measured variant effect of any
kind**. Each gene file states this in its own `anti_leakage_statement`.

**Never opened, never searched, never cited:**

- **Hanna et al. 2021**, *Cell* 184:1064-1080, doi 10.1016/j.cell.2021.01.012, PMID 33606977,
  and the local copy at `docs/hanna2021_base_editor_screens.pdf`.
- `all_genes_mutation_hits.tsv`, anything under `runs/`, and
  `knowledge/evidence/hanna2021_measured_qc.json`.
- **Any base-editor, saturation-genome-editing, deep-mutational-scanning or other multiplexed
  assay dataset** for either gene: Findlay et al. 2018 BRCA1 SGE, Starita BRCA1 variant score
  sets, BRCA2 DBD/exon SGE and HDR MAVE score sets, and MaveDB.
- **Per-variant pathogenicity or frequency resources:** ClinVar, LOVD, BRCA Exchange, BIC,
  gnomAD.
- **Precomputed per-variant predictor output:** REVEL, CADD, AlphaMissense, PolyPhen, SIFT,
  VARITY, BayesDel.
- **UniProt's "Natural variant" feature section**, because it is a disease-variant list keyed
  to specific residues. Only domains, regions, zinc fingers, repeats, motifs, compositional
  bias, modified residues, secondary structure, cross-references and the sequence were used.

**Screen-adjacent content inside otherwise-allowed sources, deliberately left out:**

- **Brzovic 2001 Figure 4** maps RING mutation locations sourced from the BIC database. Not
  used. This is why the RING interface and core lists here are computed from 1JM7 coordinates
  rather than taken from that figure.
- **Clark et al. 2012 Figure 1 and its opening section** are built on BIC data (a
  mutations-per-codon enrichment plot by exon). That is exactly the variant-frequency prior
  being excluded. Only the review's structural and binding-site content was used.
- **Williams et al. 2003 JBC 278:53007** is a protease-based folding panel over substitutions
  from breast-cancer screening programmes plus an estimate of what fraction of BRCT missense
  mutations destabilise. That is a variant-classification exercise. Excluded.
- **"Pathogenicity of the BRCA1 missense variant M1775K is determined by the disruption of the
  BRCT phosphopeptide-binding pocket"** (*Eur J Hum Genet* 2008) surfaced in a search. The
  title is an explicit pathogenicity determination. Not opened. The M1775 facts here come
  from Williams & Glover 2003 and Varma 2005 instead.
- **A structural review's claim** that "8 of 9 pathogenic mutations cluster within the HD and
  OB1 fold". Excluded: a pathogenicity-classification statement, even in a structural review.
- **Yang 2002's and Oliver 2009's "cancer-associated mutation" discussions.** Only the
  biochemical and structural observations were taken; no variant database was consulted to
  corroborate any clinical label.

**Borderline, included with the reasoning stated:** site-directed mutagenesis reported in a
structure or biochemistry paper to probe a mechanism (for example "C61G abolishes zinc
binding", "R71A abolishes nucleosome binding", "F3298A abolishes RAD51 filament binding").
These are mechanism, not screens, and the task brief explicitly allows residues with a known
structural or biochemical role. Every such entry is tagged `evidence_type:
"mutagenesis_biochem"` so a consumer can exclude the whole class with one filter.

A few of those substitutions (BRCA1 M1400V, L1407P, M1411T; BRCA2 W31C; BRCA1 F1662S,
M1663K) were originally *chosen* by their authors from patient or BIC data and then tested
biochemically. The evidence taken is the binding result, and no pathogenicity classification
is recorded for any of them. They are flagged here so they can be dropped if the bar is
stricter; filtering out `mutagenesis_biochem` removes them.

**Not used because it is not prior knowledge of these proteins:** nothing in this directory
was fitted, tuned or selected against any outcome, score or label.

## Using these files

1. Look up the position in `domains` + `regions`. That returns exactly one element with a
   `fold` and a `tolerance`. For BRCA1, `brca1_alphafold_plddt.json` gives a per-residue
   confidence as well.
2. Check `critical_residues` for an exact position match, and `motifs` for an overlap. A hit
   overrides the region-level prior: a phosphosite or a zinc ligand in a disordered region is
   not bulk linker.
3. Apply `substitution_chemistry.json`. Use signed deltas (mutant minus wild-type) for
   hydropathy, volume and charge, because the sign carries the mechanism. Use its
   `damage_mechanisms` entries, whose `signal` fields are written to combine a positional
   fact from these files with a substitution fact from that one.

Positional context first, substitution chemistry second. For proteins this disordered, where
the residue sits is the larger term.
