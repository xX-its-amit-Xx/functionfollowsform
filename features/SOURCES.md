# Sources for `features/` — what was read, how, and when

House rule: every claim carries how its source was read (FULL, PART, SCAN, ABSTRACT, SUMMARY,
SECONDHAND, NOT-OPENED). Databases queried programmatically through their own documented APIs are
recorded as FULL for the records returned, because the script read the whole record it used.

## Protein sequences and numbering (used by the position check)

| Source | Endpoint | Read | Fetched (UTC) | Used for |
|---|---|---|---|---|
| UniProtKB (Swiss-Prot, reviewed, human) | `rest.uniprot.org/uniprotkb/search`, `query=(gene:SYMBOL) AND (organism_id:9606) AND (reviewed:true)`, fields incl. `sequence` | FULL (records returned) | 2026-12-01 | gene symbol → accession, canonical sequence and length, for all 47 genes |
| UniProtKB isoform sequences | `rest.uniprot.org/uniprotkb/stream?...&includeIsoform=true&format=fasta`, and `rest.uniprot.org/uniprotkb/<id>.fasta` | FULL | 2026-12-01 | resolving BRCA1 (`P38398-7`), HNRNPU (`Q00839-2`), NF1 (`P21359-2`) |
| NCBI RefSeq protein, via E-utilities | `eutils.ncbi.nlm.nih.gov/entrez/eutils/` `esearch` + `efetch`, `db=protein`, `srcdb_refseq` | FULL | 2026-12-01 | cross-check of candidate sequences for the four non-canonical genes |
| Ensembl REST | `rest.ensembl.org/lookup/symbol/homo_sapiens/PELP1?expand=1`, `rest.ensembl.org/sequence/id/ENSP00000301396?type=protein` | FULL | 2026-12-01 | PELP1 reference sequence, 1180 aa (`ENSP00000301396`), which UniProt does not carry |

Release string returned by UniProt at fetch time is stored in `features/uniprot_map.json` under
`_meta.release`; it is recorded as reported, and noted as "not reported" if the header was absent.

No user identity is sent to any of these services: all requests carry a generic User-Agent
(`python-urllib/...`) and contain only a gene symbol or an accession.

## Screen data (read-only input, owned by the orchestrator)

| Source | Path | Read | Used for |
|---|---|---|---|
| Curated base-editing screen table | `C:\Temp\ffff\curated\guide_lfc.csv` (230,156 rows, 47 genes) | FULL, by script | the distinct (gene, position, reference amino acid) pairs that the position check verifies |
| Its own README | `C:\Temp\ffff\curated\README.txt` | FULL | column meanings; that the 671 "No Mutation" control guides are repeated per gene file |

## Structure and functional annotation (used by the feature table and the baseline)

| Source | Endpoint | Read | Fetched (UTC) | Used for |
|---|---|---|---|---|
| AlphaFold Protein Structure Database | `alphafold.ebi.ac.uk/api/prediction/<accession>`, then the model's `pdbUrl` | FULL | 2026-12-01 | per-residue solvent accessibility and pLDDT for 46 of 47 genes |
| UniProtKB sequence features | `rest.uniprot.org/uniprotkb/<accession>.json`, `features` array | FULL | 2026-12-01 | active site, binding site, metal binding, domain, region, motif, zinc finger, modified residue, mutagenesis, natural variant |

**Every structural value is from a PREDICTED model and is labelled as such**, with its AlphaFold entry id
and the residue's pLDDT carried in the same row. pLDDT below 70 means the local geometry is unreliable;
the baseline refuses to use burial below that cut-off.

Two structural gaps, recorded rather than passed over:

- **BRCA2 (P51587, 3,418 aa) has NO AlphaFold model** — the API returns 404, because the entry exceeds the
  database's length limit. So all 187 measured BRCA2 positions have functional annotation but **no**
  structural features. This matters disproportionately: ffff-cases reports BRCA2 as the single best gene
  for ClinVar-vs-screen grading (27 exact pathogenic overlaps).
- **NF1 (P21359, 2,839 aa) returns `AF-P21359-5-F1`, a 593-residue model of a different isoform**, not the
  canonical sequence. The per-residue identity check caught it; 574 of its 593 residues do agree with the
  canonical sequence and 19 do not, and `features/build_features.py` withholds structural values wherever
  the model's amino acid disagrees with the screen's. NF1 therefore has structural coverage only over
  roughly its first 593 residues.

Secondary structure is **approximated from backbone phi/psi dihedral angles**, because no DSSP binary is
installed on this machine. Every such column is prefixed `approx_`. DSSP uses backbone hydrogen bonding and
is the standard; this approximation is weaker and is a hint, not evidence.

## Numeric scales (substitution chemistry, D-014) — PROVENANCE WARNING

| Scale | Citation | Status |
|---|---|---|
| Residue volume, cubic angstrom | Zamyatnin, A.A. (1972) "Protein volume in solution", *Progress in Biophysics and Molecular Biology* 24:107-123 | **UNVERIFIED** against the paper in this session |
| Hydropathy index | Kyte, J. & Doolittle, R.F. (1982) "A simple method for displaying the hydropathic character of a protein", *Journal of Molecular Biology* 157:105-132 | **UNVERIFIED** against the paper in this session |
| Maximum solvent accessibility per residue type (RSA denominator) | Tien, M.Z. et al. (2013) "Maximum allowed solvent accessibilities of residues in proteins", *PLoS ONE* 8(11):e80635, theoretical set | **UNVERIFIED** against the paper in this session |
| Side-chain formal charge at pH ~7.2 | first principles (carboxylate, ammonium, guanidinium); histidine given +0.1 as its side-chain pKa is near 6.0 | derived, stated in `features/chemistry.py` |

All three numeric scales are entered from the published tables as known to the author of the script and
have **not** been checked against the original papers in this session. They are used for **relative**
comparisons (is this change bigger than that one), which tolerates small transcription errors, and
`features/chemistry.py --selftest` confirms they reproduce the figures D-014 itself quotes (glycine 60.1
and tryptophan 227.8 cubic angstrom). **Any absolute figure that reaches a report, a specification or the
dashboard must be checked against the paper first.** RSA is a ratio, so an error in the Tien denominators
would scale a whole residue type's accessibility and could shift a burial threshold.

## Still to be sourced (named here so the gaps are visible, not silent)

- **InterPro / Pfam** domain membership, with the InterPro release. Not yet pulled; UniProt `Domain`
  features are being used in the meantime, which is a narrower set.
- **Genomics 2 Proteins portal** (Broad/MGH) and **EBI ProtVar** — the two residue-level resources
  Amit named for "G2P" (2026-12-01); **EBI Gene2Phenotype** as a gene-level prior only. Access route
  and licence for each not yet established.
- **Protein-protein interface residues.** STRING gives partners, not residues. Needs a structure of a
  complex or a residue-level proximity annotation; if it cannot be filled, the column will say so
  rather than be left ambiguous.
