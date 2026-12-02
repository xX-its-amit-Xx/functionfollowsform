# Q3 — where every column came from, how each source was read, and what it cannot support

**Track 2 (evolutionary, sequence and structure to function), queen question Q3.**
Written 2026-12-02. Note: this directory also holds a DIFFERENT Q3 belonging to
Track 1 (`Q3-branch_rule.md`, `Q3-SPEC.md`, `Q3-propensity_*`), on beta-branched
residues in helices. Track 2's Q3 files all carry `conservation` in their name or
are `Q3-sweep.md`, `Q3-scoring.md`, `Q3-sources.md`, `Q3-SPEC-worker.md`,
`Q3-fetch_orthologs.py`, `Q3-report.py`, `Q3-sweep_grid.csv`, `Q3-scoring.json`.


Chain of custody for `Q3-conservation_score.csv`, `Q3-sweep_grid.csv` and the two
reports. Read methods are **FULL, PART, SCAN, ABSTRACT, SUMMARY, SECONDHAND,
NOT-OPENED**, per `aiscientist/HIERARCHY.md`. Quoted text appears only from FULL or
PART, with the section named.

**Terms, spelled out once each here because a document is read alone.** An
*orthologue* is the same gene in another species, inherited from a shared
ancestor, as opposed to a *paralogue*, which is a copy made by duplication inside
one genome — the distinction matters because a paralogue has often taken on a
different job and its residues are under different pressure. *Compara* is
Ensembl's comparative-genomics pipeline, which builds a gene tree per gene family
and reads orthology off that tree. *REST* means representational state transfer, a
convention for asking a web server for data over a plain URL. *UniProt* is the
curated protein-sequence database; its *canonical* sequence for a gene is the one
isoform it displays by default, and an *isoform* is one of several proteins a gene
can make by splicing its message differently. *Pfam* is a database of protein
domain families defined by statistical models of their alignments. *PAM* and
*BLOSUM* are two families of amino-acid exchangeability matrices: tables saying how
readily evolution swaps each amino acid for each other one.

---

## 1. The alignments — the only external data this work consumes

| field | value |
|---|---|
| source | Ensembl REST, `rest.ensembl.org` |
| endpoints | `/homology/symbol/human/{SYMBOL}` and `/homology/id/homo_sapiens/{ENSG}`, both with `type=orthologues; sequence=protein; aligned=1` |
| what was taken | the pairwise protein alignment Compara had already computed between the human protein and each one-to-one orthologue, plus species, taxon id, protein id, taxonomic level and percent identity |
| filter applied | `type == "ortholog_one2one"` only. One-to-one orthology is the case where neither lineage duplicated the gene, so the other species' residue is the closest thing to "the same residue" that exists |
| fetched | 2026-12-02, by `Q3-fetch_orthologs.py` |
| read method | **FULL, by script.** Every byte of each response was parsed; nothing was read from a summary. Raw responses kept gzipped at `C:\Temp\ffff-track2\raw\<gene>.json.gz` |
| genes | **47 of 47** |
| orthologues | **6,861 one-to-one orthologue alignments** in total; per gene, median 153 rows including the human row, minimum 19 (CD33), maximum 190 (NF2, PEX10) |
| bulk output | `C:\Temp\ffff-track2\msa\<gene>.A.tsv`, off the repository because it is bulk |
| licence | Ensembl data is released under a no-restriction policy for the data itself; the records were used as DATA and nothing in them was treated as instruction |

### 1a. The projection, and what it discards

Compara returns one pairwise alignment per orthologue, not a single multiple
alignment. Each orthologue is therefore placed onto the human sequence's residue
numbers: walking the pair, wherever the human side has a residue, the other
species' character is written at that human index. The result is a **star
alignment on the human reference** — every row aligned to human, and to the other
rows only through human.

- **Why this and not a de novo multiple alignment.** For a per-column statistic
  keyed to a human residue, a star alignment on human is sufficient, and it is
  safer: the human coordinate comes from Compara's gene-tree alignment rather than
  from an aligner we ran with gap-penalty constants nobody swept. Running MAFFT or
  Clustal would have added two or three more unswept constants to a statistic whose
  whole point is that its constants are swept.
- **What it discards, stated rather than hidden.** An insertion present in the
  orthologues but absent from human has no human coordinate and is dropped. So this
  alignment can say what happened AT a human residue and cannot say anything about
  material the human protein does not have. For a statistic scored at human
  positions the screen measured, that loss costs nothing; for anything about
  indels it would be fatal.

### 1b. Authentication of the human row — and the two wrong genes it caught

Before any statistic was computed, the human row of each alignment was compared
character by character with the sequence the screen's positions count along
(`features/reference_sequences.json`, the authority established in D-300,
SECONDHAND). Result: **40 of 47 genes identical**; 7 mapped through `difflib`
matching blocks, which handles an internal insertion that no constant offset can
repair.

| gene | Ensembl human length | screen reference | reference residues with no Ensembl counterpart | similarity |
|---|---|---|---|---|
| PELP1 | 1130 | 1180 (`ENSP00000301396`) | **50** | 0.978 |
| BRCA1 | 1863 | 1884 (`P38398-7`) | **22** | 0.994 |
| KRAS | 188 | 189 | **17** | 0.913 |
| NF1 | 2839 | 2818 (`P21359-2`) | 0 | 0.996 |
| HNRNPU | 825 | 806 (`Q00839-2`) | 0 | 0.988 |
| FOXA2 | 463 | 457 | 0 | 0.994 |
| STEAP3 | 498 | 488 | 0 | 0.990 |

This **independently reproduces D-300's isoform findings by a different route** —
Ensembl Compara against UniProt, rather than UniProt against the screen. PELP1's
50 unmapped residues are exactly the 50 extra N-terminal residues D-300 identified
from an upstream start codon; BRCA1's 22 correspond to its 21-residue excess over
canonical. KRAS's 17 are the C-terminal difference between the 4A and 4B isoforms,
which D-300 did not need to resolve and which is recorded here for the first time.

**A curation failure this check caught, which would otherwise have been silent.**
The endpoint `/homology/symbol/human/{SYMBOL}` resolves the symbol through
cross-references and takes the first match, which is **not always the gene named**:

| requested | returned | its length | the actual gene |
|---|---|---|---|
| `FAS` | **FASN**, fatty acid synthase | 2,511 aa | FAS, 335 aa |
| `SF3B1` | **SF3B2**, splicing factor 3b subunit 2 | 895 aa | SF3B1, 1,304 aa |
| `RNH1` | zero homologies returned | - | RNH1, 461 aa |

Nothing in the response says the wrong gene was returned. Both substitutions are
plausible-looking proteins of plausible length, and a conservation statistic
computed from FASN's alignment and attached to FAS's residue numbers would have
produced numbers for every row with no error anywhere. **The only reason this was
found is that the human row was required to equal the screen's reference sequence
character for character.** Fixed by resolving each symbol to the Ensembl gene whose
`display_name` matches it exactly (`/xrefs/symbol/homo_sapiens/{SYMBOL}` then
`/lookup/id/{ENSG}`) and fetching by that identifier. After the fix all three
authenticate as identical.

**The generalisable lesson:** an identifier lookup that accepts a human-readable
name is a guess, and a pipeline that consumes one needs a check that fails loudly
on the wrong answer. The same shape of error is behind gene-symbol collisions in
spreadsheets and behind any join on a display name rather than a key.

---

## 2. The two primary records for the exchangeability matrices

The chain-of-custody discipline applies to our own quantities, so the papers that
first established any published amino-acid scale used here are cited from the
original rather than from a review that quotes them. A scale taken from a review
is hearsay.

### 2a. Henikoff & Henikoff 1992 — BLOSUM

| field | value |
|---|---|
| citation | Henikoff S, Henikoff JG. "Amino acid substitution matrices from protein blocks." *Proceedings of the National Academy of Sciences USA* 1992;89(22):10915-10919 |
| identifiers | PMID 1438297, PMCID PMC50453, DOI [10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915) |
| **read method** | **ABSTRACT** |
| why not FULL | PubMed Central returned no full text for this record (its message: "PMC sent no full text for PMC50453"). Europe PMC's `fullTextXML` endpoint returned HTTP 500. The article exists in PMC only as scanned page images, and the PDF link is served behind a JavaScript proof-of-work interstitial. **That is a bot check, so it was not evaded and the paper is not claimed as read.** |
| what the abstract supports, quoted verbatim | "we have derived substitution matrices from about 2000 blocks of aligned sequence segments characterizing more than 500 groups of related proteins" |
| what it cannot support | the clustering procedure in detail, the log-odds scaling, and the numeric matrix entries. None of those were taken from this record |

Source: PubMed. Based on articles retrieved from PubMed.

### 2b. Dayhoff — PAM

| field | value |
|---|---|
| citation as usually given | Dayhoff MO, Schwartz RM, Orcutt BC. "A model of evolutionary change in proteins." In *Atlas of Protein Sequence and Structure*, vol. 5, suppl. 3, 1978, pp. 345-352 |
| **read method** | **NOT-OPENED** |
| why | The *Atlas* is a book series, not a journal, and is not indexed in PubMed. Measure: PubMed author search `Dayhoff MO[Author]` on 2026-12-02 returns **41 records** and this chapter is not among them; two title searches for the chapter returned **0 results each**. No legitimate free full text was found. No paywall was circumvented |
| **what this costs the work: nothing** | **No PAM matrix is used by any estimator here, and no number in any Q3 output derives from one.** It is recorded because the king's plan named it, and because a citation to a source nobody opened must be labelled rather than carried |
| why PAM was not used | the position-specific log-odds needs either a background composition or a conditional substitution probability for its prior. A PAM matrix is a rate matrix that must first be raised to a chosen evolutionary distance, and that distance would be a sixth constant with no principled setting — it would make the estimator *less* sweepable, not more informed |

### 2c. The BLOSUM numbers actually used, and their separate provenance

Only the BLOSUM62 **background amino-acid frequencies** enter the code, as one of
four arms of the `background` sweep (`BLOSUM62_BG` in `Q3-conservation.py`). The
matrix scores themselves are not used.

| field | value |
|---|---|
| file | `https://ftp.ncbi.nlm.nih.gov/blast/matrices/BLOSUM62`, also BLOSUM45 and BLOSUM80, fetched 2026-12-02, 2,122 bytes each, saved at `C:\Temp\ffff-track2\papers\ncbi_BLOSUM62.txt` |
| **read method** | **FULL** (the whole file; it is 25 lines) |
| verbatim, from the file header | `#  BLOSUM Clustered Scoring Matrix in 1/2 Bit Units`, `#  Blocks Database = /data/blocks_5.0/blocks.dat`, `#  Cluster Percentage: >= 62`, `#  Entropy =   0.6979, Expected =  -0.5209` |
| what this establishes | that the distributed matrix is the 62%-clustering member of the family, in half-bit units, built from Blocks database release 5.0 |
| what it does NOT establish | that these numbers match the 1992 paper's own table. The paper was not opened (2a), so the distributed file is a **SECONDHAND** copy of the published matrix and is labelled so wherever used |
| why three matrices were fetched and only one used | BLOSUM45, 62 and 80 differ only in the clustering percentage applied to the SAME Blocks database by the SAME method. Under the project's rule that two estimates built the same way are one estimate, they are **one witness, not three**, so comparing them would have measured nothing and the comparison was not run |

---

## 3. Every column of `Q3-conservation_score.csv`

3,658 rows, one per distinct (gene, position, reference amino acid, alternative
amino acid). 3,270 are missense; 388 are stop-gains.

| column | where it comes from | computed or observed |
|---|---|---|
| `gene` | the screen table, via `features/residue_features.csv` | observed |
| `position` | the screen's own numbering, counting along `features/reference_sequences.json`. **This is the column the score is keyed to.** | observed |
| `canonical_position` | carried through from `residue_features.csv` for joining to UniProt-numbered annotation. **Not used for indexing anything here.** 138 rows have none: PELP1's first 50 residues have no UniProt-canonical position at all (D-300) | observed |
| `ref_aa`, `alt_aa` | the screen table. `alt_aa` is `*` for a stop-gain | observed (the EDIT is predicted, see §4) |
| `entropy_rw` | **computed.** Shannon entropy in bits of the reweighted, pseudocounted column distribution. LOW means conserved | computed |
| `jsd` | **computed.** Jensen-Shannon divergence in bits between that distribution and the background. HIGH means conserved | computed |
| `subst_logodds` | **computed.** log2(frequency of `alt_aa` in this column / its background frequency). Strongly NEGATIVE means the family avoids this change here. Empty for stop-gains, because `*` is not an amino acid and has no column frequency | computed |
| `n_eff` | **computed.** Effective number of sequences at the column after identity reweighting at 0.80. **Read `Q3-sweep.md` §3 before using it as a depth measure: it correlates +0.885 with conservation across the 47 genes** | computed |
| `gap_frac` | **computed.** Weighted share of orthologues with no residue in the column | computed |
| `depth_ok` | **computed.** `n_eff >= 3 and gap_frac <= 0.5`. True for 2,459 of 3,658 rows (67.2%). **This gate is partly a conservation gate; prefer the next two columns** | computed |
| `n_species_in_column` | **computed.** Unweighted count of orthologue species carrying a residue there. Correlates **-0.170** with conservation, against `n_eff`'s +0.885, so it is the depth measure that does not select on the signal | computed |
| `depth_ok_species` | **computed.** `n_species_in_column >= 20`. True for 3,577 of 3,658 rows (97.8%) | computed |
| `n_seqs_in_alignment` | number of rows in that gene's alignment, including human | observed |
| `is_stop_gain` | the screen table | observed |

All three estimator values are at the **registered default grid point**:
identity threshold 0.80, gap cut 0.50, pseudocount 1.0, background = the
amino-acid composition of the 47 human reference sequences, Neff floor 3.0. For
any other grid point, `Q3-sweep_grid.csv` carries the scores and
`Q3-conservation.py` recomputes the rows.

**No predicted structure and no structure prediction enters this file.** RSA and
pLDDT are used only inside confound check 3, where they come from
`features/residue_features.csv` and are AlphaFold-derived, hence **predicted and
labelled predicted** there.

---

## 4. What this data cannot support

1. **It cannot say that a position is not conserved.** It can say that a column's
   entropy is high *given* 153 median vertebrate orthologues and this weighting.
   Invariance across vertebrates is a weak statement about a protein that is also
   present in fungi and bacteria; a column could be free to vary in vertebrates
   and fixed across all life, or the reverse. No non-vertebrate sequence was used,
   so the depth of time sampled is roughly the vertebrate radiation and nothing
   deeper.
2. **It cannot say anything about the four amino acids the editor never makes.**
   The screen's cytosine base editor introduces only 16 of the 20 amino acids,
   because creating a proline (codon CCN), alanine (GCN), glycine (GGN) or valine
   (GTN) needs a cytosine that a C-to-T editor can only destroy (D-306,
   SECONDHAND). The substitution log-odds is defined for all 380 possible
   substitutions and is the estimator that generalises to the unreachable ones,
   but **no row in this file validates it on any of them**, because no such row
   exists. Its performance there is extrapolation.
3. **It cannot distinguish "tolerated" from "never edited".** That is a property
   of the assay, not of this file: a near-zero log fold change is ambiguous at an
   editing-failure rate of roughly a third (D-045, SECONDHAND). Nothing in an
   alignment can repair a contaminated negative class.
4. **It cannot establish conservation independently of our one alignment source.**
   Three estimators computed from one Compara orthologue set are one estimate
   measured three ways, not three witnesses. A second, independently sourced
   alignment is Q2's deliverable.
5. **It cannot speak for PELP1's first 50 residues or for any position with no
   alignment column.** Those rows carry empty estimator fields rather than a
   neutral value, so a consumer that treats blank as zero will be wrong.
6. **It is not a test-box result.** Every number comes from the panel-wide curated
   screen, which contains the test box's three target genes.
