# UniProt position check for the 47 screen genes — RESOLVED

**Verdict: the screen table's protein numbering is sound, and every position is now mapped.**
3545 of 3545 distinct (position, reference amino acid) pairs across all 47 genes match their
reference sequence exactly — but only once four genes are keyed to a non-canonical sequence.

## What was being tested, and why it blocked everything

Every edited row of the screen table says "at protein position *p* of gene *G*, the reference amino
acid is *X*, and the base editor changed it to *Y*". Nothing in the released data states which protein
sequence *p* counts along. A protein can have several isoforms of different lengths, so position 1500
of one isoform is a different residue from position 1500 of another. If we attach a feature (buried or
exposed, inside a domain, at an active site) to the wrong residue, every downstream number is wrong and
nothing in the pipeline would complain. So the check is a single equality, applied to every pair:

```
sequence[position - 1] == reference_amino_acid
```

It is a strong test, not a formality: a wrong frame gives roughly 1 match in 20 by chance (5%), because
there are 20 amino acids. A correct frame gives 100%. There is no ambiguous middle.

## Result

- Genes resolved: **47 of 47**
- Pairs matching exactly: **3545 / 3545 (100.00%)**
- Genes on the UniProt canonical sequence: **43**
- Genes needing a different sequence: **4** — BRCA1, HNRNPU, NF1, PELP1
- Genes still unresolved: **0**

### The four exceptions, and what each one actually is

| gene | sequence to use | length | UniProt canonical length | why the canonical is wrong |
|---|---|---|---|---|
| BRCA1 | `P38398-7` | 1884 | 1863 | screen uses the 1884 aa isoform; UniProt canonical is 1863 aa |
| HNRNPU | `Q00839-2` | 806 | 825 | screen uses the 806 aa isoform; UniProt canonical is 825 aa |
| NF1 | `P21359-2` | 2818 | 2839 | screen uses the 2818 aa isoform, i.e. WITHOUT the 21-residue exon-23a insertion that the 2839 aa canonical contains |
| PELP1 | `ENSP00000301396` | 1180 | 1130 | screen uses a 1180 aa reference = UniProt canonical (1130 aa) plus 50 extra N-terminal residues from an upstream start codon; UniProt has no isoform for it |

**NF1 is the instructive one.** Its mismatch could not be repaired by sliding the numbering along by
a constant, which is what a different start codon would produce. Instead, positions in the first part of
the protein fitted at offset 0 and positions after a certain point fitted at offset +21. That pattern is
the signature of an *internal* insertion: the canonical sequence contains the 21-residue exon-23a
insertion and the screen's sequence does not, so the two frames agree before the insertion site and
diverge by exactly 21 after it. The general principle: a constant offset means a different end; a
position-dependent offset means a different middle, and only the actual alternative sequence fixes it.

**PELP1** needed Ensembl, because UniProt lists no isoform with the extra 50 N-terminal residues. Its
1180-residue sequence is the 1130-residue UniProt canonical with 50 residues prepended, verified by
direct string comparison of the overlapping part. 14 of its 218 changes fall inside those first 50
residues and therefore have no UniProt-canonical position at all; they exist only on this sequence.

## Per gene

| gene | sequence used | source | length | pairs | exact | exact % | max position |
|---|---|---|---|---|---|---|---|
| ARNT | `P27540` | uniprot_canonical | 789 | 112 | 112 | 100.00% | 783 |
| BAK1 | `Q16611` | uniprot_canonical | 211 | 26 | 26 | 100.00% | 207 |
| BAX | `Q07812` | uniprot_canonical | 192 | 33 | 33 | 100.00% | 192 |
| BCL2L1 | `Q07817` | uniprot_canonical | 233 | 35 | 35 | 100.00% | 227 |
| BCL2L2 | `Q92843` | uniprot_canonical | 193 | 25 | 25 | 100.00% | 187 |
| BRCA1 | `P38398-7` | uniprot_isoform | 1884 | 140 | 140 | 100.00% | 1867 |
| BRCA2 | `P51587` | uniprot_canonical | 3418 | 187 | 187 | 100.00% | 3403 |
| CD33 | `P20138` | uniprot_canonical | 364 | 57 | 57 | 100.00% | 362 |
| CD81 | `P60033` | uniprot_canonical | 236 | 26 | 26 | 100.00% | 196 |
| CUL3 | `Q13618` | uniprot_canonical | 768 | 50 | 50 | 100.00% | 763 |
| EEF2 | `P13639` | uniprot_canonical | 858 | 124 | 124 | 100.00% | 856 |
| ELOF1 | `P60002` | uniprot_canonical | 83 | 10 | 10 | 100.00% | 73 |
| ERBB2 | `P04626` | uniprot_canonical | 1255 | 217 | 217 | 100.00% | 1255 |
| FAS | `P25445` | uniprot_canonical | 335 | 23 | 23 | 100.00% | 321 |
| FBXO42 | `Q6P3S6` | uniprot_canonical | 717 | 124 | 124 | 100.00% | 714 |
| FOXA2 | `Q9Y261` | uniprot_canonical | 457 | 74 | 74 | 100.00% | 451 |
| HNRNPU | `Q00839-2` | uniprot_isoform | 806 | 87 | 87 | 100.00% | 799 |
| HPRT1 | `P00492` | uniprot_canonical | 218 | 21 | 21 | 100.00% | 190 |
| HRAS | `P01112` | uniprot_canonical | 189 | 32 | 32 | 100.00% | 180 |
| ICAM1 | `P05362` | uniprot_canonical | 532 | 102 | 102 | 100.00% | 515 |
| KPNB1 | `Q14974` | uniprot_canonical | 876 | 80 | 80 | 100.00% | 850 |
| KRAS | `P01116` | uniprot_canonical | 189 | 7 | 7 | 100.00% | 145 |
| MCL1 | `Q07820` | uniprot_canonical | 350 | 62 | 62 | 100.00% | 298 |
| MED12 | `Q93074` | uniprot_canonical | 2177 | 300 | 300 | 100.00% | 2175 |
| NF1 | `P21359-2` | uniprot_isoform | 2818 | 223 | 223 | 100.00% | 2804 |
| NF2 | `P35240` | uniprot_canonical | 595 | 59 | 59 | 100.00% | 594 |
| NFE2L2 | `Q16236` | uniprot_canonical | 605 | 50 | 50 | 100.00% | 601 |
| NRAS | `P01111` | uniprot_canonical | 189 | 18 | 18 | 100.00% | 178 |
| NUDT5 | `Q9UKK9` | uniprot_canonical | 219 | 16 | 16 | 100.00% | 191 |
| PAX8 | `Q06710` | uniprot_canonical | 450 | 77 | 77 | 100.00% | 448 |
| PELP1 | `ENSP00000301396` | ensembl_translation | 1180 | 218 | 218 | 100.00% | 1179 |
| PEX10 | `O60683` | uniprot_canonical | 326 | 48 | 48 | 100.00% | 323 |
| PEX6 | `Q13608` | uniprot_canonical | 980 | 181 | 181 | 100.00% | 966 |
| PIK3CA | `P42336` | uniprot_canonical | 1068 | 93 | 93 | 100.00% | 1052 |
| PMAIP1 | `Q13794` | uniprot_canonical | 54 | 6 | 6 | 100.00% | 53 |
| POLR1C | `O15160` | uniprot_canonical | 346 | 46 | 46 | 100.00% | 339 |
| PSMA6 | `P60900` | uniprot_canonical | 246 | 10 | 10 | 100.00% | 244 |
| RNH1 | `P13489` | uniprot_canonical | 461 | 71 | 71 | 100.00% | 446 |
| RPS20 | `P60866` | uniprot_canonical | 119 | 2 | 2 | 100.00% | 55 |
| SF3B1 | `O75533` | uniprot_canonical | 1304 | 120 | 120 | 100.00% | 1291 |
| SLC25A28 | `Q96A46` | uniprot_canonical | 364 | 54 | 54 | 100.00% | 354 |
| SNRPD1 | `P62314` | uniprot_canonical | 119 | 5 | 5 | 100.00% | 89 |
| SOX10 | `P56693` | uniprot_canonical | 466 | 66 | 66 | 100.00% | 464 |
| STEAP3 | `Q658P3` | uniprot_canonical | 488 | 67 | 67 | 100.00% | 488 |
| TFRC | `P02786` | uniprot_canonical | 760 | 52 | 52 | 100.00% | 754 |
| TNFSF10 | `P50591` | uniprot_canonical | 281 | 23 | 23 | 100.00% | 276 |
| YAP1 | `P46937` | uniprot_canonical | 504 | 86 | 86 | 100.00% | 498 |

## Consequences for the rest of the project

1. **Nothing may key features off a bare gene symbol plus position.** It must go through
   `features/reference_sequences.json`, which names the sequence per gene.
2. **AlphaFold and UniProt feature coordinates are canonical-numbered.** For BRCA1, HNRNPU, NF1 and
   PELP1 the screen position must be translated to canonical numbering before any such annotation is
   read, or dropped where no canonical position exists (the 14 PELP1 N-terminal changes).
3. **The 3,545-pair total is the denominator for coverage claims**, and 7 pairs were skipped because
   their reference letter is not one of the 20 standard amino acids.

Built 2026-12-01T20:40:14Z by `features/build_reference.py`. Sources listed in `features/SOURCES.md`.

