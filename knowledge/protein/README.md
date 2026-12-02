# Protein prior knowledge: BRCA1, BRCA2, HNRNPU, KPNB1, SF3B1

> BRCA1 and BRCA2 came first and the sections below up to [Using these files](#using-these-files)
> describe them. HNRNPU, KPNB1 and SF3B1 were added afterwards against the same schema and the
> same verifier; see [HNRNPU, KPNB1 and SF3B1](#hnrnpu-kpnb1-and-sf3b1).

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

---

# HNRNPU, KPNB1 and SF3B1

Added 2026-12-01 against the schema above, checked by the same `verify.py`. Three genes, all three
delivered. Nothing was cut.

| File | What it is |
| --- | --- |
| `hnrnpu.json` | HNRNPU / SAF-A (UniProt Q00839-1, 825 aa): 3 domains, 24 regions, 31 critical residues, 17 motifs |
| `kpnb1.json` | KPNB1 / importin-beta-1 (Q14974-1, 876 aa): 19 domains, 20 regions, 169 critical residues, 12 motifs |
| `sf3b1.json` | SF3B1 (O75533-1, 1304 aa): 23 domains, 13 regions, 271 critical residues, 20 motifs |
| `sequences/Q00839.fasta`, `Q14974.fasta`, `O75533.fasta` | the canonical sequences the files are numbered against |
| `hnrnpu_alphafold_plddt.json`, `kpnb1_alphafold_plddt.json`, `sf3b1_alphafold_plddt.json` | per-residue AlphaFold pLDDT, one float per position, index 0 = residue 1 |
| `hnrnpu_rsa.json`, `kpnb1_rsa.json`, `sf3b1_rsa.json` | per-residue computed relative solvent accessibility, keyed by position as a string |

```
$ python3 knowledge/protein/verify.py
...
TOTAL: 1102 cited claims across the 5 gene files, plus 9 damage mechanisms
TOTAL: 142 distinct source entries across all files
1195 assertions run, 0 failed
```

All three sequence CRC64 checksums reproduce UniProt's: `5D4EC4188436831F` (825 aa),
`F3BB8B73E7E51639` (876 aa), `12F051757D2B9DEE` (1304 aa). All three lengths were confirmed against
UniProt rather than assumed. Every `critical_residues` wild-type identity was checked against the
shipped sequence and every one passes: 31, 169 and 271 residues. Every citation key resolves.
`verify.py` additionally re-derives every range's `alphafold.mean_plddt` from the shipped
per-residue pLDDT file and checks the three side files for length and range.

## The headline fact, per gene

These three proteins sit at three different points on the folded-to-disordered axis, and the
prediction story is different for each.

- **KPNB1 is folded end to end** and is the mirror image of BRCA1. AlphaFold gives one unbroken
  run from residue 2 to 875 at pLDDT >= 70, a global mean of 94.8, and zero residues in the
  very-low band. CATH-Gene3D and SUPERFAMILY each cover the whole chain with one superfamily.
  Curated disorder is only 1-14, 440-464 and 565-576, which are conformational hinges. So
  "where does the residue sit" means "how buried is it", and `kpnb1_rsa.json` answers that for
  all 876 positions; 29.8% of the chain is at RSA < 0.05.
- **HNRNPU has no experimental structure at all**, of any domain, by any method, in any species.
  It also has **no experimental disorder measurement**: no DisProt entry, no curated or
  PDB-derived disorder in MobiDB, and no CD, NMR, SAXS or limited-proteolysis report in any paper
  read. Everything structural in that file is prediction, homology, or inference from biochemistry.
  Its folded part, by AlphaFold, is the SAP domain plus one contiguous 283-678 module, about 28%
  of 825 residues.
- **SF3B1 is two proteins stapled together and both halves carry signal.** The C-terminal half is
  a 20-repeat HEAT superhelix (463-1304), 29.7% buried. The N-terminal half is *not* uniformly
  tolerant: it holds five U2AF-ligand motifs with invariant tryptophan anchors, two pseudo-ULMs
  that look identical and bind nothing, and a four-helix partner-binding element that is partly
  folded even when free.

## Extensions to the schema, beyond those already listed

- **`fold` takes a fourth value, `partially_structured`**, used twice, both in HNRNPU. Tile
  267-282 is the disputed N-terminal boundary of the SPRY domain, where six databases put the
  boundary on either side and AlphaFold gives mean pLDDT 67.1 with 25% of residues >= 70 and none
  below 50. Tile 673-683 straddles the point where AlphaFold's confident run ends (678), six
  residues past UniProt's ATPase boundary (672). Calling either `structured` or `disordered` would
  assert something the evidence does not support, and `disorder_to_order` would assert a binding
  mechanism that is not in evidence either.
- **`evidence_type` takes a fourth value, `computed_from_sequence`**, for facts re-derived from the
  canonical sequence rather than from coordinates or a paper: initiator methionines, the HNRNPU
  Walker A P-loop glycines, and the position of HNRNPU's *missing* Walker B glutamate.
- **`tolerance_rule` is a new top-level field** on all three files. It states in one place the rule
  by which every `tolerance` and `severity` value was assigned, so a reader can check the labels
  against the numbers in the same record instead of taking them on trust. For KPNB1 and SF3B1 the
  rule is mechanical: a structured tile with >= 25% of residues at computed RSA < 0.05, or with
  three or more computed partner contacts, gets `low`; any other structured tile gets `medium`.
- **`burial_1QGK` / `burial_7B9C` / `burial_alphafold_model` on every range**, carrying n,
  percent of residues at RSA < 0.05, and mean RSA for that tile. For a HEAT solenoid this is the
  equivalent of what pLDDT was for BRCA1, and it is what makes the tolerance rule auditable.
- **`helix_A_outer_convex` / `helix_B_inner_concave` on every KPNB1 HEAT repeat**, with a
  `helix_assignment_evidence` field saying plainly that the ladder is derived rather than
  retrieved and good to about +/- 3 residues.
- **`numbering_frames` on HNRNPU**, a machine-readable map of the three incompatible numbering
  frames in that literature with the conversion rule for each. See the numbering traps below.
- **`aliases` on HNRNPU and SF3B1**, because much of their primary literature uses SAF-A, hnRNP U,
  SF3b155 or SAP 155 rather than the HGNC symbol.

## What we computed ourselves

Load-bearing facts were computed from deposited coordinates rather than taken from prose. These
carry `evidence_type: "computed_from_PDB"` or a `computed_*` citation key. Contacts are at a 4.0 A
heavy-atom cutoff (4.5 A for the small-molecule ligands); RSA is Shrake-Rupley with a 400-point
sphere, a 1.4 A probe and Tien et al. 2013 Ala-X-Ala maxima.

- **Every structure's numbering was verified residue by residue against the canonical sequence
  before any contact was recorded.** Twenty-five chains across the three genes. This is what caught
  the KPNB1 sequence conflicts and confirmed that none of the SF3B1 structures carries an offset.
- **KPNB1: the convex and concave surfaces are functionally disjoint, with no exceptions.** Across
  fifteen chains we computed 33 FG-nucleoporin contacts, 61 importin-alpha/snurportin IBB contacts,
  52 RanGTP contacts and 58 non-IBB cargo contacts. Every FG contact that lies in a helix lies on an
  outer A helix (26 of 26). Every IBB, RanGTP and cargo contact that lies in a helix lies on an
  inner B helix (53 of 53, 34 of 34, 48 of 48). **The intersection of the FG set with the union of
  the other three is empty.** This is the single most predictive computed fact in this addition: an
  A-helix substitution can impair translocation through the pore while leaving cargo binding intact,
  and a B-helix substitution can do the reverse.
- **KPNB1: the RanGTP and cargo sites overlap.** E281, N285, D288, D340, W342 and D579 contact both
  RanGTP and an IBB domain; V55, P106, Y156, Q159, Q239, E274 and Q278 contact RanGTP and non-IBB
  cargo. W342 contacts five different ligands.
- **KPNB1: the Ran interface extends far beyond what the classic 1-462 fragment can see.** The
  full-length cryo-EM complex adds contacts at H520, N523 (HEAT 12), T571, R574, I575, D579
  (HEAT 13), V624 (HEAT 14), A662-V666 (HEAT 15) and D753 (HEAT 17).
- **SF3B1: the branch-point adenosine was identified geometrically.** The 2.10 A structure's
  branch-site oligo is CAGAUACUAACAC, carrying the UACUAAC consensus at nucleotides 5-11.
  Computing contacts one nucleotide at a time shows that exactly one adenosine, A10, reaches the
  deep pocket, contacting K1071 at 2.76 A, K1149 at 2.78 A, R1075, V1110, V1114 and F1153. Every
  other nucleotide touches only the shallow channel.
- **SF3B1: the splicing-modulator tunnel *is* the branch-adenosine pocket**, computed independently
  of any paper saying so. The pladienolide B and spliceostatin A ligands contact L1066, K1067,
  A1068, H1069, K1071, R1074, R1075, V1078, N1079, V1110, C1111, V1114, F1153 and Y1157 between
  them, the two sets differing only in that pladienolide B has K1071 and N1079 where spliceostatin A
  has H1069 and C1111. Five of those 14 — K1071, R1075, V1110, V1114, F1153 — are also computed
  branch-adenosine contacts, and **13 of the 14 are also computed PHF5A-interface residues** (the
  one exception is N1079). So a substitution in this cluster sits in three functional surfaces at
  once, and these drugs are substrate-competitive residue by residue.
- **SF3B1: the ordered/disordered boundary, from coordinates.** 6EN4 and 7B9C each model 463-1304
  continuously with no internal gap; 5IFE models 463-485, 490-1097, 1107-1304; the sub-3 A cryo-EM
  maps start at 489, 490 or 491. AlphaFold's confident run is 464-1103 and 1105-1304. Independently,
  DisProt ends its disordered region at 462.
- **SF3B1: how much of 1-462 is ordered depends entirely on which complex**, and every range was
  read from coordinates. Early-B spliceosome: 82-98, 103-129, 173-190, 204-259, 300-328, 394-447,
  454-485, 490-1304. Minor activated spliceosome: 82-96, 101-128, 130-176, 394-424, 441-1304.
  A-like U2 snRNP: 394-415 and 491-1304 only. Mature 17S U2 snRNP: 490/491-1304 only.
- **HNRNPU: relative solvent accessibility of the AlphaFold model**, because no experimental
  structure exists. Clearly labelled as accessibility of a *prediction*, shipped with the pLDDT that
  qualifies it, and meaningless in the pLDDT-30 regions.
- **HNRNPU: the motifs were re-derived from the sequence.** Walker A is GLPGAGKT at 504-511 with a
  second threonine at 512. Walker B is FILDQTN at 577-583, so the aspartate is D580 and position 581
  is **glutamine** where a canonical AAA+ carries the catalytic glutamate. A regex scan of the whole
  ATPase region 488-672 for a hydrophobic triple followed by two acidic residues returns **no match**:
  this protein binds and hydrolyses ATP without a Walker B glutamate.
- **SF3B1: the motif inventory was re-derived.** The only tryptophans in 1-470 are W200, W218, W232,
  W254, W293, W310, W338, W386, W388. `RWDETP` occurs exactly three times, at 231, 292 and 337,
  which are the cores of ULM3, ULM4 and ULM5 — so the "RWDETP repeat" described in 1998 without
  knowing its function *is* the U2AF-ligand motif. There are 34 Thr-Pro dipeptides, 29 of them
  before residue 460.
- **SF3B1: the 20-repeat map was accepted only after two checks**, because it is published nowhere
  as text (it exists as labels over an alignment in a raster supplement). The 20 intervals tile
  491-1276 exactly, each repeat ending one residue before the next begins, and the repeat lengths
  are 34-46 residues with a mean of 39.3, consistent with the fold family they were aligned to.

## Numbering traps we hit

1. **HNRNPU has three numbering frames, not two,** and mixing them silently corrupts every residue
   number past 212. All three were established by fetching sequences and diffing them.
   **Frame A** is today's canonical, 825 aa (UniProt sequence version 6, RefSeq NP_114032.2).
   **Frame B** is 806 aa (isoform Q00839-2, RefSeq NP_004492.2), the form used in much of the
   primary literature; it lacks canonical 213-231 (`KKKAEGGGGGGRPGAPAAG`), so canonical >= 232
   equals frame B + 19. **Frame C** is 824 aa and was the canonical sequence from 2000-05-30 to
   2009-07-07; deleting canonical residue 230 from version 6 reproduces version 5 exactly, so
   canonical >= 231 equals frame C + 1. The insertion point is genuinely ambiguous between
   canonical 229 and 230 because removing either alanine gives the same string, so neither is
   claimed. The rules are in the file as `numbering_frames`.
2. **Frame C is not theoretical.** The 2004 arginine-methylation paper prints its cluster as
   "amino acids 778 to 793" while the 16-mer it quotes, `RGNYNQNFRGRGNNRG`, sits at canonical
   779-794. 779 - 1 = 778 and 794 - 1 = 793: an exact frame-C match, which corroborates frame C
   from a real paper rather than being an off-by-one typo.
3. **The frame conversion was validated in both directions.** UniProt's HNRNPU ATPase region
   488-672 is the 2017 paper's own frame-B "aa 469-653" plus 19 at both ends. That paper's K491A
   and D561A become canonical K510 and D580, and the conversion is *forced* rather than chosen:
   canonical 510 is Lys while 491 is Pro, and canonical 580 is Asp while 561 is Gln. Two later
   papers independently print the same substitutions as K510A and D580A in frame A.
4. **The deposited importin-beta coordinates differ from the current human canonical at exactly
   two positions.** 1QGK, 1QGR, 9BAW and 9BFC have His at 97 and Arg at 863 where Q14974-1 has Gln
   and Thr; 1F59, 1O6O and 1O6P have His at 97. These are precisely the two positions UniProt flags
   as `Sequence conflict` "in Ref. 1; AAA82869", so those structures were solved from the original
   cDNA. Numbering is otherwise identical at every remaining position across all fifteen chains,
   and neither 97 nor 863 is in any computed interface. Nothing records H97 or R863 as a wild type.
5. **2QNA is numbered 126-881, five residues past the end of an 876-residue protein.** Tested at
   offsets 0, +5 and -5: offset 0 gives 737 matches and 2 mismatches, the others fewer than 40 each.
   So it uses human numbering and its residues from 876 on are a C-terminal expression tag.
6. **A stale UniProt cross-reference claims HNRNPU has an NMR structure.** Entry version 110 (2009)
   carried a PDB cross-reference to 1ZRJ for Q00839 plus a `TURN` feature at 24-25 derived from it.
   1ZRJ is the SAP domain of **HNRNPUL1**, a different protein; the cross-reference was a
   mis-mapping and has been removed. Any code reading an archived UniProt version will conclude
   otherwise. This file treats 1ZRJ only as a 65%-identical homologue over HNRNPU 6-42.
7. **SF3B1 repeat indices are not comparable between UniProt and the structural literature.** When a
   paper says the drug pocket is in "HEAT repeats 15-17" it means the 20-repeat numbering,
   H15-H17 = 1052-1165. In UniProt's eleven-repeat numbering those are repeats 9-11. Any code that
   joins a paper's repeat index to UniProt's repeat table is wrong by four. UniProt's eleven map
   onto H2-H6, H8, H10, H14, H15, H17, H18 with 0 to +5 residue offsets, and it omits H1, H7, H9,
   H11, H12, H13, H16, H19, H20 and the C-terminal anchor. Two omissions matter: **H1** carries the
   helix that inserts into the branch-helix major groove, and **H16 is the conformational hinge**.
8. **The brief we were given had four wrong premises and we recorded the corrections.** The HEAT
   A/B helix convention is the opposite way round from what we assumed: **B** helices are the inner
   concave ligand-binding layer and **A** helices the outer convex nucleoporin-binding layer. The
   PDB residue ranges we started from were construct ranges, not modelled ranges. 2PEH is the
   SPF45/RBM17 UHM and 6N3E/6N3F are Tat-SF1, not U2AF2 or RBM39. And "Cretu et al. 2018 Nat Commun
   9:4677" does not exist; the real pair is Cretu 2018 *Mol Cell* 70:265 (pladienolide B, 6EN4) and
   Cretu 2021 *Nat Commun* 12:4491 (spliceostatin A 7B9C, sudemycin D6 7OMF).

## Residue-identity errors in the published literature

Caught by checking every claimed residue against the sequence. None is encoded.

- A primary importin-beta structure paper writes "Glu627"; position 627 is **aspartate** in Q14974
  and in the 1QGK coordinates, and 626 is the glutamate, so the correct pair is E626 and D627. The
  same paper writes "Val861"; position 861 is **leucine**. Both were independently confirmed from
  our own computed contact lists, which return D627 and L861.
- A 2025 importin-beta paper describes a salt bridge to "importin beta E46 in HEAT 1"; position 46
  is **asparagine** and lies in HEAT 2.
- Two further misquotations surfaced, "N400" and "F752"; position 400 is **serine** and 752 is
  **tyrosine**. Y752 is a real computed IBB contact.
- A primary SF3B1 paper lists branch-site-backbone contacts as "K1071, R1106, N1107, R1109, K1149".
  Position 1107 is **glutamine** and 1108 is asparagine, and that paper's own 2.10 A coordinates
  model GLN 1107. Encoded as Q1107 on the coordinates, with the discrepancy recorded. The other
  four verified.
- A SF3B1 cryo-EM paper states its deposition as 5ZD5, which does not exist; the entry is **5ZYA**.
- A 2024 HNRNPU paper's methods misstate the isoform-2 deletion as 218-231 (14 residues) when it is
  213-231 (19 residues), and misprint two of six composition percentages for a region whose other
  four match exactly.

## Sources

Fetched 2026-12-01. Primary structure papers were preferred over reviews and load-bearing facts
were checked against two independent sources or recomputed.

**Databases:** UniProt (Q00839, Q14974, O75533) and UniSave for the HNRNPU sequence-version history;
InterPro 111.0 with Pfam, PROSITE, SMART, CDD, CATH-Gene3D, SUPERFAMILY and PANTHER; the PDB via
RCSB and PDBe; MobiDB 5; DisProt; AlphaFold DB (pLDDT only).

**KPNB1:** Cingolani 1999 *Nature* 399:221 (1QGK/1QGR, the 19-repeat architecture and the
A-outer/B-inner convention), Vetter 1999 *Cell* 97:635 (1IBR), Bayliss 2000 *Cell* 102:99 (1F59),
Bayliss 2002 *JBC* 277:50597 (1O6O/1O6P), Andrade 2001 *JMB* 309:1, Cingolani 2002 *Mol Cell*
10:1345 (1M5N), Bednenko 2003 *JCB* 162:391 (the measured nucleoporin dissociation constants and the
second, C-terminal nucleoporin site), Koerner 2003 *JBC* 278:16216 (the tryptophan alanine scan),
Wohlwend 2007 *JMB* 374:1129 (2QNA), Mitrousis 2008 *JBC* 283:7877 (2P8Q/2Q5D), Otsuka 2008 *PNAS*
105:16101, Bhardwaj 2010 *Biochemistry* 49:5042 (3LWW), Lott 2011 *BBA* 1813:1578, Choi 2014 *Acta
Cryst D* 70:1050 (3W5K), Ivic 2019 *Mol Cell* 73:1191, Ko 2025 *Nat Commun* 16:11425
(9BAW/9N86/9BFC/9N85/9N87/9YB5, the only full-length ligand-bound models), Christie 2016 *JMB*
428:2060.

**HNRNPU:** Aravind & Koonin 2000 *TiBS* 25:112 (the SAP domain), Romig 1992 *EMBO J* 11:3431,
Kiledjian & Dreyfuss 1992 *EMBO J* 11:2655 (the RGG box), Göhring 1997 *EMBO J* 16:7361, Kipp 2000
*MCB* 20:7480 (the synthetic SAF-box peptide, the only evidence any part of this protein folds
independently), Kipp 2000 *JBC* 275:5031 (the mapped caspase-3 site and D100A), Herrmann 2004 *JBC*
279:48774 (PRMT1 methylation), Kukalev 2005 *NSMB* 12:238 (actin), Obrdlik 2008 *MCB* 28:6342,
Berglund & Clarke 2009 *BBRC* 381:59, Li 2013 *JCB* 201:361 (the prion-like-domain survey), Guo 2014
*MCP* 13:372 (methylarginine mass spectrometry), Nozawa 2017 *Cell* 169:1214 (the ATPase, its
activity and its Walker mutants), Izumi & Funa 2019 *Cells* 8:390, Kolpa 2022 *Mamm Genome* 33:366
(G29A), Wavelet-Vermuse 2022 *Cancers* 14:3732, Edson 2023 *MicroPubl Biol* (polyphosphoinositides),
Miyaji 2023 *PLoS One* 18:e0289599 (the rat orthologue), Kletzien 2024 *Biochemistry* and 2024 *JMB*
436:168702 (the measured RNA-binding domain), Sharp 2025 *PLoS Genet* 21:e1011719, Sharp 2026 *MBoC*
37:br22, Zhang 2026 *Adv Sci* (K181). Homologue SAP structures used only as fold proxies: 1ZRJ
(HNRNPUL1), 1JJR (Ku70), 1V66 (PIAS1), 1H1J/4UZW (Tho1), 2DO1 (SARNP), 7N99 (SDE2), 2JX3 (DEK).

**SF3B1:** Wang 1998 *Genes Dev* 12:1409 and Gozani 1998 *MCB* 18:4752 (the Thr-Pro repeats and the
crosslinking placement), Thickman 2006 *JMB* 356:664 (the seven tryptophans, the two pseudo-ULMs and
the only experimental disorder measurement on this protein), Schellenberg 2006 *PNAS* 103:1266
(2F9D/2F9J), Spadaccini 2006 *RNA* 12:410 (2FHO, the partly preformed helices), Cass & Berglund 2006
*Biochemistry* 45:10092, Corsini 2007 *NSMB* 14:620 (2PEH), Schellenberg 2011 *RNA* 17:155 (3LQV),
Loerch 2014 *JBC* 289:17325 (4OZ1), Cretu 2016 *Mol Cell* 64:307 (5IFE, the 20-repeat map, the polyU
crosslinks, the PHF5A sites and the C-terminal anchor), Teng 2017 *Nat Commun* 8:15522, Cretu 2018
*Mol Cell* 70:265 (6EN4, the modulator tunnel and the hinge), Finci 2018 *Genes Dev* 32:309 (5ZYA),
Zhang X 2018 *Cell Res* 28:307, Loerch 2019 *JBC* 294:2892 (6N3E/6N3F, the ULM1-5 numbering),
Zhang Z 2020 *Nature* 583:310, Cretu 2021 *Nat Commun* 12:4491 (7B9C/7OMF, the polypyrimidine
channel), Galardi 2022 *JBC* 298:102224 (7SN6, the only SF3B1-U2AF2 structure), Tholen 2022
*Science* 375:50 (7Q3L/7Q4O, the highest-resolution SF3B1-with-RNA), Schmitzova 2023 *Nature*
617:842, Zhang W 2024 *Cell Res* 34:428 (8H6L), Zhang X 2024 *NSMB* 31:835 (7EVN), Bai 2021
*Science* 371 (7DVQ, the **minor** spliceosome), Gajduskova 2026 *Nat Commun* 17:4577.

Full citations with DOIs and PMIDs are in each file's `sources` map. DOIs and PMIDs were taken from
the pages they appear on rather than from memory. Some declared sources back prose in `notes` or
`why` rather than a citation key; `verify.py` lists those separately so nothing is hidden.

## Disagreements between sources

Recorded in the files rather than silently resolved. The full lists are in each file's `notes`;
these are the ones that most change a prediction.

- **How many HEAT repeats SF3B1 has:** 20 (every structural paper), 22 (a 1998 sequence-only
  alignment), 11 (UniProt's incomplete HMM set). We use 20 and record all three.
- **Where SF3B1's solenoid starts:** eight published candidates spanning 441 to 529 (441/442, 453,
  462, 463, 488, 489/490/491, 491, 529). We tile the span 425-490 into two tiles rather than pick
  one, because picking one is a modelling choice and not a fact.
- **Whether E281 and D288 are the only KPNB1 residues shared between the IBB and RanGTP sites**, as
  a 2025 paper states. Our computation on **that paper's own deposited coordinates** also finds
  N285, D340, W342 and D579. The likeliest cause is that the paper counts only salt bridges and
  hydrogen bonds while a 4.0 A heavy-atom cutoff also counts van der Waals contact. Both recorded.
- **Which ribose hydroxyl of the branch adenosine SF3B1 K1071 hydrogen-bonds:** the 2'-OH, which is
  the step-one nucleophile, or the 3'-OH. The distinction is mechanistically real. Both printed,
  neither picked.
- **The size of SF3B1's modulator pocket:** one paper's text says seven residues while its own
  figures label eight, and a second paper names a partly different eight. The computed union has
  fourteen and contains all of them.
- **Whether KPNB1 I178D impairs nuclear import:** the structural paper says it reduces binding and
  import; a later quantitative study using the same substitution says it has little or no effect on
  import. Both agree it weakens nucleoporin binding and leaves importin-alpha binding untouched.
- **UniProt's KPNB1 "334-419 Ran-GTP binding" region is contradicted by the coordinates** and
  carries no evidence tag. Our computation places Ran contacts over 10-342 and again at 520-753, and
  finds nothing between 343 and 519. It is recorded as a `negative_result` motif so a consumer does
  not use it. UniProt's "329-342 IAB-binding" ("IAB" looks like a typo for IBB) captures only 3 of
  the IBB contacts and must not be read as "the IBB-binding region".
- **Which HNRNPU domain binds SAR/MAR DNA:** the SAP domain is necessary and sufficient (human,
  partly denaturing assays); the C-terminal RG domain is predominant and the SAP domain nearly
  dispensable (rat orthologue, deletion constructs); or the protein does not bind chromatin via DNA
  at all and binds chromatin-associated RNA through the RGG box (human, in cells). All three are in
  the literature and the assays differ.
- **HNRNPU's bipartite DNA-binding domain was retracted in substance by the laboratory that proposed
  it.** The second "indispensable" region is recorded as a refolding determinant, not a DNA-binding
  determinant.
- **HNRNPU's RGG box has five published widths spanning 26 to 152 residues.** They are not measuring
  the same thing: the 26-residue 714-739 motif is the conserved core, while the measured minimal
  high-affinity RNA-binding domain is 673-809. The isolated 26-mer binds most RNAs above 5 uM; the
  673-809 fragment binds at 62-960 nM, so most of the affinity comes from residues outside both
  RGG motifs.
- **UniProt annotates SF3B1 regions as both "Disordered" and containing observed helices.** We
  traced each helix to its source entry: they come almost entirely from the 2.60 A early-B
  spliceosome and the 2.89 A activated **minor** spliceosome. So it is not a factual conflict, it is
  conditional order, and both are recorded with the source and the complex. Two caveats stay open:
  the minor-spliceosome ranges are from a different machine, and whether to trust those N-terminal
  backbone traces is unresolved (the per-residue missing-atom flag does not discriminate — 90% of
  modelled N-terminal residues and 94% of solenoid residues both have missing side-chain atoms in
  that deposition, so it is side-chain-incomplete throughout rather than a poly-alanine trace in
  one region).
- **The nine mutually inconsistent SPRY/B30.2 boundaries for HNRNPU** (starts 267 to 357, ends 461
  to 497) are all recorded as `functional_annotations` rather than collapsed.

## Honest gaps

- **HNRNPU has no experimental structure of any domain by any method in any species.** Confirmed six
  ways: an RCSB accession search returns zero hits while the same query shape returns 65 entries for
  Ku70 and 1 for the HNRNPUL1 paralogue; UniProt carries zero PDB cross-references and zero
  secondary-structure features; PDBe SIFTS returns 404; and a permissive sequence-similarity search
  returns only the paralogue. Orthologues are also all zero.
- **HNRNPU has no experimental intrinsic-disorder data of any kind**, and its predictors disagree
  from 26.1% to 60.7% disorder content.
- **HNRNPU's SPRY domain has no experimental structure, no experimental boundary, no paper written
  about it and no known ligand.** Recorded as profile-inferred with an explicit null for function.
  No PubMed record exists for SPRY or B30.2 together with any alias of this gene.
- **HNRNPU's "AAA+" label is weaker than its ATPase activity.** The activity is measured; the fold
  rests on a homology model whose template is a polynucleotide kinase 3'-phosphatase, not an AAA+
  ATPase. And the Walker B element is degenerate.
- **HNRNPU 465-487 is confidently folded in the AlphaFold model and has no functional claim anywhere
  in the literature.** An explicit null rather than a guess.
- **Not one published single-residue substitution probes HNRNPU SAP-domain DNA binding or RGG RNA
  binding**, with the single exception of G29A. The field has only truncations, deletions and block
  substitutions. Several deletion alleles cannot be encoded at all because their boundaries appear
  only in figures.
- **No functional consequence of HNRNPU arginine methylation has ever been demonstrated.**
  Localisation and stability were tested and are unaffected; the effect on RNA binding was never
  tested. The modification is constitutive and quantitative across more than twenty cell lines,
  which argues for a static tag rather than a signal.
- **Phase separation is not established for HNRNPU.** It scores highly in a prion-like-domain
  survey, but that is a sliding-window sequence likelihood with no residue range, and there is no
  prion, amyloid or droplet assay on this protein. The two papers claiming it were paywalled
  abstracts, one resting on inhibitor sensitivity with the authors' own hedge.
- **The only experimental disorder measurement on SF3B1 covers 190-344** (far-UV circular
  dichroism). DisProt's famous "1-462 disordered" region carries evidence code ECO:0006220, which
  means *missing residue coordinates in an X-ray model* — it is "not modelled", not a measurement,
  and it is not independent of the crystallography. No limited proteolysis, SAXS or HDX on SF3B1
  1-450 was found; that is recorded as not obtained, not as absent.
- **No paper names a single SF3B1-side residue at the PHF5A interface**, so every PHF5A contact here
  except UniProt's five curated sites is computed. No paper prints a complete RNA-channel roster
  either. No structure used here has a polypyrimidine tract modelled, so SF3B1's H4-H7 channel has
  no computed contact list. A residue-level roster for the post-catalytic loose state does not exist.
- **SF3B1's per-repeat boundaries are published only as figure labels in a raster supplement.** They
  pass two independent consistency checks but have never appeared as text.
- **KPNB1's per-repeat A/B helix boundaries are not published per residue anywhere.** They exist
  only inside a 1999 figure with no residue numbers, in a paper with no supplementary information.
  Our ladder is derived from UniProt's PDB-derived helix features paired within each repeat, good to
  about +/- 3 residues, and is labelled as derived in the file.
- **Apart from four tryptophans, no point mutagenesis exists for any KPNB1 IBB-contact residue.**
  The best-characterised surface has the weakest functional validation and the worst-characterised
  (the convex A helices) has the best.
- **KPNB1's FG site and its full IBB arch are never resolved in the same crystal.** 1F59, 1O6O and
  1O6P stop at 440-441 and 1M5N at 485, so those residue lists come from different crystals. Stated
  rather than hidden.
- **Low-resolution structures were excluded from every contact computation** (6N88 at 6.20 A, 6N89
  at 7.50 A, 9QEJ at 6.20 A). Related: do not encode "the histone H1 globular domain binds
  importin-beta" — that assignment was made at 6.2-7.5 A and a later refinement against the same map
  places the globular domain inside importin-7's cavity instead.
- **No conservation or ortholog analysis** was attempted for any of the three genes.

## Anti-leakage for these three genes

Each file states this in its own `anti_leakage_statement`. **No measured variant effect of any kind
is encoded**: no multiplexed-assay score, no pathogenicity classification, no allele frequency, no
mutation recurrence or hotspot information, no precomputed per-variant predictor output.

**Never opened, never searched, never cited:** Hanna et al. 2021 *Cell* 184:1064-1080
(doi 10.1016/j.cell.2021.01.012, PMID 33606977) and any local `hanna2021*` file;
`all_genes_mutation_hits.tsv`; anything under `runs/`, `knowledge/evidence/` or any `private/`
folder; ClinVar, gnomAD, COSMIC, DECIPHER, LOVD, MaveDB; REVEL, CADD, AlphaMissense, PolyPhen, SIFT.
**UniProt's "Natural variant" section was not read** — most UniProt calls used an explicit field
allowlist so the variant block was never returned. **AlphaFold DB's `*-aa-substitutions.csv`,
`*-hg19.csv` and `*-hg38.csv` files were never fetched**: they are AlphaMissense output and they are
served from the same endpoint as the pLDDT files that *were* used.

**Excluded as a class, unopened:**

- **The entire HNRNPU-related neurodevelopmental-disorder and epilepsy patient-variant literature.**
  120 titles were triaged and none opened: every case report and review of HNRNPU-related
  neurodevelopmental disorder, the epileptic-encephalopathy papers, the variant-reclassification and
  episignature papers, a lymphoma somatic-mutation paper, and two UniProt references that are
  resequencing studies. Those papers' structural remarks are inseparable from per-patient variant
  lists.
- **SF3B1's cancer-variant literature.** A deep-mutational-scanning study of the spliceosome
  (Beusch et al. 2023 *Mol Cell* 83:2578) and several reviews framed on oncogenic variants were
  rejected unopened. The whole SF3B1-SUGP1 literature was treated as out of scope because it is
  organised around one hotspot substitution.

**Screen-adjacent content inside otherwise-allowed sources, deliberately left out:**

- **SF3B1's structural papers' cancer-mutation sections and figures were not transcribed.** That
  includes one paper's claim linking a surface groove of the superhelix to the spatial distribution
  of mutated residues, whose structural half cannot be quoted without carrying the hotspot claim; a
  2025 paper whose entire residue-level discussion is a wild-type versus hotspot-mutant comparison
  (only its two general wild-type claims are kept); and one cryo-EM paper's figure legend naming
  four hotspot positions, from which only the separable helicase facts are reported.
- **UniProt's single SF3B1 `Mutagenesis` annotation is a hotspot substitution and is not encoded**,
  even though it is formally a mutagenesis record, because *selecting that position is itself the
  variant-frequency prior*.
- **UniProt's single-residue SF3B1 `Site` annotations were not used as the source for the PHF5A and
  SF3B3 interfaces.** They are curated from a paper whose cancer-mutation analysis could have driven
  the curator's selection. Those interfaces are computed from coordinates instead, so a residue is
  in this file because the geometry puts it there, not because a curator picked it. The five RNA
  sites are kept, because they trace to that paper's photo-crosslinking experiment, which stands on
  its own.
- **One HNRNPU structural paper's supplementary figure discusses a somatic-mutation cluster from a
  cancer database, and its discussion carries a gene-level haploinsufficiency statement.** Those
  sentences were read inside an otherwise-allowed paper and are deliberately not reported; the
  paper's structural and biochemical content is kept.

**One deliberate tightening, stricter than the brief required.** Three SF3B1 structural papers name
a small set of modulator-pocket residues as positions recovered from in-vitro splicing-modulator
resistance selection. Those were chosen by drug pressure rather than patient recurrence, so they
would pass the `mutagenesis_biochem` bar. We record them **only** as coordinate-derived
pocket-lining residues, with no resistance context and no fold-change, because resistance selection
is still a measured variant effect on a phenotype. Nothing is lost: the computed 4.5 A contact shell
around the ligands contains every one of them on purely geometric grounds. Consequently
**`sf3b1.json` contains no `mutagenesis_biochem` entry at all.**

**Borderline, included with the reasoning stated:** site-directed mutagenesis reported in
structural, biochemical or cell-biological papers to probe a mechanism — KPNB1 I178, E214, F217,
Y255, I263, L612, F688, L695, W342, W430, W472, W864; HNRNPU D100, G29, S14, S26, K181, K247,
K510, D580, the RTQKK actin block and the 4KR ubiquitination set. Every one is tagged
`evidence_type: "mutagenesis_biochem"` so the class can be dropped with one predicate, and every
construct was confirmed to be engineered rather than taken from a variant database. Two carry extra
caveats recorded in the files: the KPNB1 tryptophan alanine scan is MeSH-indexed under *Rats* and
the construct species could not be confirmed, though the residue numbers match human Q14974
exactly; and HNRNPU's four 4KR lysines were predicted from a phosphosite database rather than mapped
by mass spectrometry, and were only ever tested as a set of four, which is why they sit at low
severity.

Two published **negative** results are deliberately encoded as such, because a predictor needs them
as much as the positives: KPNB1 L695R has no reported effect on nucleoporin binding at a position
that looks equivalent to damaging ones, and SF3B1 W254 and W310 are pseudo-ULMs whose sequence looks
like a ULM anchor and which bind no U2AF-homology motif at all. The KPNB1 tryptophan scan is the
same shape: W864A alone is damaging while W342A, W430A and W472A alone are silent and become severe
only in combination.
