# Q2 SPEC: `conservation_depth`, a Track 2 skill and its harness adapter

For a worker who did not do this research. Everything needed to write the code is
below: inputs, outputs, formulas, exact paths, and the failure modes with the
behaviour required for each. The research behind it is in
`Q2-ALIGNMENT-DEPTH-SOURCES.md`; read section 2 and section 8 of that file before
writing a line, because they are the two places where a plausible-looking
implementation is wrong.

## 0. One paragraph of what and why

The skill answers, for one (gene, position), **how much evolutionary evidence
exists at that position, and therefore what a conservation claim about it is
allowed to say.** It does not score conservation. It returns the depth, the
effective depth, and the smallest departure from invariance that depth could have
detected, from two independently sourced alignments. Any Track 2 conservation
feature must call this first and must carry its answer, because the measured
median effective depth of the orthologue alignment is 6.70 sequences against a
naive count of 156, and at that depth the honest statement about 79% of measured
positions is "cannot tell".

## 1. Build-time pipeline (already implemented; the worker's job is to wire it up and keep it honest)

Run in this order. Each step is resumable and skips finished units.

| # | script (in `aiscientist/track1-firstprinciples/`) | writes | notes |
|---|---|---|---|
| 1 | `Q2-fetch_compara.py` | `C:\Temp\ffff-track2\raw\compara\<gene>.json`, `_release.json` | Ensembl REST 116, Compara vertebrates 116 |
| 2 | `Q2-resolve_ensembl_ids.py` | `C:\Temp\ffff-track2\raw\compara_byid\<gene>.json`, `_id_resolution.json` | resolves the Ensembl gene ID from UniProt and refetches the genes where the symbol route returned a paralogue |
| 3 | `Q2-fetch_pfam.py` | `C:\Temp\ffff-track2\raw\pfam\` (`<gene>.matches.json`, `<PF>.meta.json`, `<PF>.hmm.txt`, `seed/<PF>.seed.sto`, `canonical/<acc>.fasta`, `_manifest.json`) | InterPro API |
| 4 | `Q2-fetch_taxonomy.py` | `C:\Temp\ffff-track2\raw\taxonomy\<taxid>.json`, `_taxonomy.json` | 199 taxa |
| 5 | **`aiscientist/track2-evolutionary/authenticate_msa.py`** | `authentication_record.json` | **GATE. Exits 2 on any failure. Nothing downstream may run on a non-zero exit.** |
| 6 | `Q2-build_depth.py` | `C:\Temp\ffff-track2\msa\<gene>.A.fasta`, `<gene>.B.fasta`; `track2-evolutionary/alignment_depth.csv`, `alignment_depth_summary.json`, `alignment_build_log.json` | refuses to run unless step 5's record says `passed` AND each gene's reference sequence still hashes to the value recorded there |
| 7 | `Q2-depth_report.py --sweep` | `alignment_depth_by_gene.csv`, `alignment_depth_pooled.json`, `Q2-depth_sensitivity.json` | per-gene table and the reweighting-threshold sweep |
| 8 | `Q2-write_sources_md.py` | `track2-evolutionary/alignment_sources.md` | generated, never hand-edited |

Shared library: `Q2-msa_lib.py` (mapping, FASTA/Stockholm I/O, alignment builders,
sequence weights, detection floor, clade order). Loaded by file path because the
filename contains a hyphen.

## 2. Inputs

| input | path | what is taken from it |
|---|---|---|
| authoritative reference sequence per gene | `features/reference_sequences.json` | `genes[G].sequence`, `.sequence_id`, `.uniprot_accession`, `.is_canonical`. **This file, and only this file, defines what a position means.** |
| measured positions and their reference amino acid | `features/residue_features.csv` | `gene`, `position`, `ref_aa`, `ref_aa_matches_reference_sequence` (use rows where it is `True`; 42 rows are blank and are excluded with the denominator stated) |
| structure cross-check | `features/residue_annotation.csv` | `structure_residue_matches_ref_aa`; 19 rows are `False`, all of them NF1 at positions 574-592 (reported, not asserted: it bears on Track 1's structural features, not on the alignment) |
| alignments | `C:\Temp\ffff-track2\msa\<gene>.{A,B}.fasta` | row 1 is always the human/screen reference row; all rows are `len(reference)` characters |
| depth table | `aiscientist/track2-evolutionary/alignment_depth.csv` | 62,544 rows = 31,272 positions x 2 sources |

**Never key anything off a gene symbol plus a position.** Go through
`reference_sequences.json` (D-300). **Never use a gene symbol as a database
query**: `/homology/symbol/human/FAS` returns FASN. Resolve to the accession or the
Ensembl gene ID first.

## 3. The runtime skill

### 3.1 Signature

```
conservation_depth(gene: str, position: int, source: str = "both")
  -> dict
```

`position` is a **screen position** - a position along
`reference_sequences.json[gene].sequence`. If a caller has a UniProt-canonical
position, it must be translated first (`canonical_position` column, or
`features/position_map.json`); for 50 PELP1 residues there is no canonical
position at all and for KRAS, BRCA1, FOXA2, HNRNPU, NF1, STEAP3 the two rulers
differ.

### 3.2 Return value

```json
{
  "gene": "KRAS",
  "screen_position": 12,
  "canonical_position": 12,
  "screen_sequence_id": "P01116",
  "ref_aa": "G",
  "A": {"n_seqs": 162, "n_eff": 1.0, "gap_frac": 0.0, "n_clades": 19,
         "depth_ok": false, "detection_floor": 0.95},
  "B": {"n_seqs": 60, "n_eff": 46.17, "gap_frac": 0.0, "n_clades": 0,
         "depth_ok": true, "detection_floor": 0.063},
  "verdict": "B_only",
  "statement": "Alignment A cannot resolve tolerance below 95% at this position (n_eff 1.0 from 162 sequences). Alignment B can resolve below 6.3% (n_eff 46.2, Pfam seed, domain-only). Any conservation claim here rests on B.",
  "read_method": "FULL, by script",
  "sources": {"A": "Ensembl Compara vertebrates release 116, fetched 2026-12-02",
               "B": "InterPro/Pfam seed alignments, fetched 2026-12-02"}
}
```

`verdict` is one of `both_ok`, `A_only`, `B_only`, `neither` - computed, never
guessed, from the two `depth_ok` flags. `statement` is generated from the numbers
by a fixed template; it must never contain the words "conserved" or "not
conserved" without a number and a measure in the same sentence.

### 3.3 Rules and formulas, exactly

Let the alignment for (gene, source) have `R` rows after the reference row, and
let column `p` hold the characters at screen position `p`.

```
n_seqs(p)   = count of rows with a residue (one of the 20 standard letters) at p
gap_frac(p) = 1 - n_seqs(p) / R
              # for source B, R is the row count of the Pfam FAMILY covering p,
              # not of the gene's whole B alignment; see F11

identity(i, j) = (# columns where both rows have a residue and the residues are equal)
                 / (# columns where both rows have a residue)
                 and 0 whenever that denominator < 20

w_i      = 1 / max(1, |{ j : identity(i, j) >= 0.80 }|)      # i is similar to itself
n_eff(p) = sum of w_i over rows i that have a residue at p

detection_floor(p) = 1 - 0.05 ** (1 / n_eff(p))      and 1.0 when n_eff(p) == 0

depth_ok(p) = n_eff(p) >= 28.433 and gap_frac(p) <= 0.5
```

28.433 is `log(0.05) / log(1 - 0.10)`: the effective depth needed to detect a
residue tolerated in one vertebrate in ten, at one-sided 95%. Both 0.10 and 0.05
are module constants (`RESOLUTION_WANTED`, `ALPHA`) and must stay constants: a
caller that wants a different resolution changes the constant and gets a new
threshold from the same formula, rather than a new magic number.

`n_clades(p)` = distinct clade labels among the rows with a residue at `p`. The
label is the first match of `Q2-msa_lib.CLADE_ORDER` (33 ordered taxon names)
against the NCBI lineage from Ensembl `/taxonomy/classification`. **It is a
computed label and must be reported as computed.** Source B carries no species, so
`n_clades` is 0 for every B row: that is missing information, not zero clades, and
the skill must say so rather than returning 0 bare.

### 3.4 Hard behaviours

1. If `authentication_record.json` is missing, or `passed` is not `true`, or any
   gene's reference sequence no longer hashes to its recorded `screen_sha256_16`,
   **raise and return nothing**. Do not degrade to a partial answer.
2. If the position has no row in `alignment_depth.csv` for a source, return that
   source as `{"n_seqs": 0, "n_eff": 0.0, "gap_frac": 1.0, "n_clades": 0,
   "depth_ok": false, "detection_floor": 1.0, "absent": true}`. Never interpolate
   from a neighbouring position. Never silently fall back to the other source.
3. Clamp nothing and round nothing before the comparison; round only for display.
4. Every returned dict carries `read_method` and `sources`.

## 4. The harness adapter

One tool the sandbox agent can call:

```
tool name:  conservation_depth
input:      {"gene": "<symbol>", "position": <int>, "source": "A"|"B"|"both"}
output:     the dict in 3.2, serialised
errors:     {"error": "<reason>"} and a non-zero status for every case in 3.4.1
```

The adapter must refuse an unknown gene with the list of the 47 it knows, rather
than returning empty depth, because an empty depth reads as "no conservation" and
that is the exact failure this deliverable exists to prevent.

## 5. Failure modes, with required behaviour

| # | failure | how it shows up | required behaviour |
|---|---|---|---|
| F1 | a gene symbol resolves to a paralogue | alignment human row has the wrong length, or the right length and the wrong gene (SNRPD1 vs SNRPD2, 119 vs 118) | assertion C7: compare the Ensembl gene ID in the Compara response against UniProt's cross-references; **exit 2** |
| F2 | a canonical sequence is fetched for a non-canonical gene | mapping offsets by a whole exon; every score still looks normal | assertions C1 and C5: sequence ID must equal D-300's, and canonical length must differ from screen length for exactly BRCA1, HNRNPU, NF1, PELP1; **exit 2** |
| F3 | Compara's representative protein is a different isoform from the screen's | screen positions with no column (KRAS 18, BRCA1 22, PELP1 50) | record `n_seqs=0`, `n_eff=0`, `detection_floor=1.0`; never shift onto a neighbour |
| F4 | an InterPro range is read as a screen range | Pfam domains land a few residues off for 7 genes | assertion C6: translate canonical to screen first and assert character equality; **exit 2** |
| F5 | near-identical sequences counted as independent evidence | `n_seqs` 156 and a near-zero entropy everywhere | `n_eff` with 0.80 reweighting, reported beside `n_seqs` always |
| F6 | incomplete gene models inflate `n_eff` | 717 of 6,861 rows below 50% identity to human; dropping them moves `frac depth_ok` from 26.4% to 3.5% | keep `perc_id` in every FASTA header; expose a `min_perc_id` parameter; report the sweep with any aggregate claim |
| F7 | `n_eff` read as a conservation score | highest `n_eff` genes (FAS 99, BRCA2 61) are the *least* conserved | the template in 3.2 must never put `n_eff` in a sentence about importance |
| F8 | B's absence read as B's disagreement | 56.5% of positions have no Pfam domain | `absent: true`, and the pooled denominators (13,603 / 31,272 positions; 1,565 / 3,545 measured) in any aggregate |
| F9 | a second session overwrites the alignments | `C:\Temp\ffff-track2\msa\` is shared and already holds 80 files from another session | write to a per-session subdirectory, or check the FASTA's reference row against `reference_sequences.json` on load and fail if it differs |
| F11 | source B's gap fraction computed across all of a gene's Pfam rows | a fully occupied domain column reports ~0.5+ gaps and fails `depth_ok` on how the file is packed; it moved B's covered `depth_ok` from 0.178 to 0.566 | group B rows by the `pfam=` field in the FASTA header, compute every statistic within the family, credit each column to the family with the most residues there |
| F10 | the depth table and the alignments drift apart | CSV built from an older FASTA | `Q2-build_depth.py` writes both in one run; the adapter verifies the hash recorded in `authentication_record.json` |

## 6. Acceptance tests the worker must make pass

1. `authenticate_msa.py` exits **0** on the current caches and **2** when
   `Q2_COMPARA_BYID_DIR` points at a directory holding only `_id_resolution.json`
   (which forces the symbol-route alignments and must produce exactly 3 C7
   failures: FAS, SF3B1, SNRPD1).
2. `conservation_depth("PELP1", 7)` returns `A.absent == true` and
   `canonical_position == null`. There are 50 such positions.
3. `conservation_depth("KRAS", 12)` returns `A.depth_ok == false` with
   `A.detection_floor >= 0.9`. KRAS's 162 orthologues are worth about one.
4. `conservation_depth("CD33", 100)` returns `A.n_clades <= 2`, and the statement
   names the clade restriction.
5. `conservation_depth("FAS", 100)` is served from the ID-route alignment: 335
   positions, not 2,511. A length of 2,511 anywhere in FAS's pipeline is a
   regression to the FASN bug.
6. Pooled regression numbers, recomputed from the CSV, must match
   `alignment_depth_pooled.json`: A covers 31,182/31,272 with median `n_eff` 6.70
   and median floor 0.360; B covers 13,603/31,272 with median `n_eff` 46.17 and
   median floor 0.063.
7. No file under `sandboxes/ffff-proto5/private/` is opened by anything in this
   pipeline. Grep the scripts for `proto5`; the expected count is zero.

## 7. What the skill must refuse to do

- Return a conservation score. It returns depth. A separate skill may score, and
  must carry this one's `depth_ok` and `detection_floor` into its own output.
- Average `n_eff` across a gene and call it the gene's conservation. Every per-gene
  criterion in this project turned out to be downstream of protein length (+0.844,
  D-038), and `n_eff` correlates with evolutionary rate, which correlates with
  gene family and with length.
- Fill a missing position from a neighbour, from the other source, or from a
  default.
- Be tuned against `ffff-proto5`. Development and comparison happen on `ffff-val`
  only (HIERARCHY.md).
