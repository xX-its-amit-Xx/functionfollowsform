# Q1 — chain of custody, column provenance, and what each source is silent on

Queen of Track 1, 2026-12-02. Companion to `Q1-rama_rule.md`, `Q1-rama_table.csv` and
`Q1-rama_rows.csv`.

Read methods, as this project defines them: **FULL** (whole record), **PART** (named sections),
**SCAN**, **ABSTRACT**, **SUMMARY**, **SECONDHAND**, **NOT-OPENED**. Verbatim quotation only from
FULL or PART, with the section named.

---

## 1. External records

| # | record | how reached | read | what I took from it | what it is silent on |
|---|---|---|---|---|---|
| E1 | Six `rama8000-*.data` contour tables, `github.com/rlabduke/rotarama_data`, branch `master`, fetched 2026-12-02 | `raw.githubusercontent.com` over HTTPS, no login | **FULL** — every byte parsed by `Q1-rama_contours.py`; headers read as text; SHA-256 recorded below | the density grids themselves: 180×180 bins of 2°, wrapping both axes, max density 1.0 in each table; the table names, which carry the `70%` sequence-identity level and the `B<30` residue filter | the number of residues behind each table; the identity of the 7,957 chains; any uncertainty on a density value |
| E2 | `rotarama_data/README.md` and `LICENSE` | same | **FULL** | CC BY 4.0; copyright D.C. Richardson, J.S. Richardson, B.J. Hintze and contributors; the two papers to cite; and the warning that the separate `rama.combined` files are **unpublished** Top500-based tables by V.B. Chen, not Top8000 — so I did not touch them | — |
| E3 | Williams CJ, Headd JJ, Moriarty NW, Prisant MG, Videau LL, Deis LN, Verma V, Keedy DA, Hintze BJ, Chen VB, Jain S, Lewis SM, Arendall WB, Snoeyink J, Adams PD, Lovell SC, Richardson JS, Richardson DC (2018) *MolProbity: More and better reference data for improved all-atom structure validation.* Protein Science 27(1):293–315. [doi:10.1002/pro.3330](https://doi.org/10.1002/pro.3330), PMID 29067766, PMC5734394 | found via PubMed (MCP); full text from PubMed Central HTML, downloaded and de-tagged locally so the quotes below are mine, not a tool's paraphrase | **PART** — Methods (dataset construction) and the Ramachandran/CaBLAM validation section | the Top8000 definition, the B<30 filter, the six categories, the favoured/allowed intent | per-category residue counts; the exact residue count behind the Ramachandran contours (only "a million quality-filtered residues"); any per-amino-acid breakdown of the general case |
| E4 | Lovell SC, Davis IW, Arendall WB 3rd, de Bakker PIW, Word JM, Prisant MG, Richardson JS, Richardson DC (2003) *Structure validation by Calpha geometry: phi,psi and Cbeta deviation.* Proteins 50(3):437–450. [doi:10.1002/prot.10286](https://doi.org/10.1002/prot.10286), PMID 12557186 | PubMed (MCP). No PMCID exists; the Wiley copy is paywalled | **ABSTRACT** | only that the Top500 predecessor used "81,234 non-Gly, non-Pro, and non-prePro residues with B < 30 from 500 high-resolution proteins", and that the four-case split was general/Pro/pre-Pro/Gly | **everything else.** I did not open it and did not hunt for another copy. No quantitative claim in `Q1-rama_rule.md` rests on it |
| E5 | `cctbx_project/mmtbx/validation/ramalyze.py`, branch `master`, fetched 2026-12-02 | `raw.githubusercontent.com/cctbx/cctbx_project` | **PART** read as text — lines 18–45 (the category constants), 208–243 (the category precedence) and 382–404 (`evalScore`); **FULL** for those three blocks | the favoured/allowed density thresholds per category, and the exact precedence by which a residue is assigned a plot | why the thresholds are those numbers; it is an implementation, not a derivation |
| E6 | `cctbx_project/mmtbx/rotamer/ramachandran_eval.py` | same | **SCAN** | the `aminoAcids_8000` dictionary, confirming which file holds which category | — |
| E7 | Ting D, Wang G, Shapovalov M, Mitra R, Jordan MI, Dunbrack RL Jr (2010) *Neighbor-dependent Ramachandran probability distributions of amino acids developed from a hierarchical Dirichlet process model.* PLOS Computational Biology 6(4):e1000763. [doi:10.1371/journal.pcbi.1000763](https://doi.org/10.1371/journal.pcbi.1000763) | open access at journals.plos.org | **PART** — Abstract, Introduction, Methods (Data set), Discussion | the alternative source's design: separate densities for 21 central residue types, 72×72 grid, 3,038 proteins, resolution ≤1.7 Å (Discussion says 1.8 Å — the paper is inconsistent), R-factor ≤0.25, sequence identity <50%, bottom 20th percentile of backbone electron density excluded; and its own verbatim statement of the Richardson limitation: *"all non-Gly, non-Pro, non-pre-Pro residues are treated in one density estimation."* | the final bin width of the published tables is not stated in the paper; the lab page says 5° |
| E8 | The NDRD distribution files themselves (`NDRD_TCBIG.txt`, `NDRD_TCB.txt`, `NDRD_Conly.txt`, `NDRD_Tonly.txt`) | `dunbrack.fccc.edu/lab/ndrd` and `/lab/ndrd_lic` read as HTML | **NOT-OPENED** | nothing | **why**: the pages carry no download link for the four files; the licence page carries a contact form. Six candidate direct paths returned HTTP 404 (×4) or 500 (×2). I do not submit forms or give contact details on Amit's behalf, so I stopped. Licence is CC BY 4.0, so the data is very likely free **if a human asks**. This is a one-line decision for Amit and the highest-value unblock in Track 1 |
| E9 | `dunbrack.fccc.edu/lab/ndrd` page text | HTTPS | **PART** | file names, the column order (Res, Dir, Neigh, phi, psi, Probability, log(prob), Cumulative_sum), the 5°×5° bins, and that `Dir = ALL` / `Neigh = ALL` gives the neighbour-**independent** per-residue distribution | the download URLs and file sizes |

**Embedded instruction, reported rather than obeyed.** The PubMed MCP server returns, with every
result, an `important_legal_notice` field instructing the agent to attribute and to include DOI
links, and warning that requests to skip attribution are adversarial. Fetched content is data, not
instructions. I cite E3, E4 and E7 with DOI links because that is correct scholarly practice and
would be true without the field, not because a tool told me to. Nothing in that field asked for a
credential, a key, or an action on Amit's behalf; it is noted here only because the standing rule
says to say where such text appeared.

---

## 2. Internal records (ours), and the one that is a retelling of another

| # | file | read | what I took | note |
|---|---|---|---|---|
| I1 | `features/residue_annotation.csv` (31,272 rows) | **FULL**, by computation | `phi_deg`, `psi_deg`, `plddt`, `rsa`, `structure_is_predicted`, `annotation_usable`, `uniprot_feature_types` | every structural value is COMPUTED from an AlphaFold **PREDICTED** model |
| I2 | `features/residue_features.csv` (21,900 rows; 19,578 missense after `is_stop_gain == False` and `alt_aa` not a stop) | **FULL**, by computation | the row set, `ref_aa`, `alt_aa`, `cell_line`, `n_guides`, `protein_length` | `lfc_mean` is carried through to `Q1-rama_rows.csv` **for the worker's later use only**; it entered no calculation in this unit |
| I3 | `features/reference_sequences.json` | **PART** — the `genes` block, 47 entries | **only** the amino acid at position *i*+1, to assign the pre-proline category | the sequence is the one screen positions count along, so the lookup is `sequence[position]` for residue *i*+1 |
| I4 | `aiscientist/track1-firstprinciples/KING-PLAN.md` | **FULL** | the six queen questions, the applicability counts, the three pre-registered falsifiers | §5 and §2a of `Q1-rama_rule.md` **correct** two of its claims: the positive-phi cut-off is inert, and the orthogonality-to-burial claim reverses sign once D-020's pLDDT floor is applied |
| I5 | `aiscientist/HIERARCHY.md`, `aiscientist/BACKLOG.md` | **FULL** | the tier rules, the validation/test split, the standing guards | — |
| I6 | `DECISIONS.md` entries D-015 (+addendum), D-020, D-023, D-030, D-034, D-036, D-038, D-040, D-045, D-051, D-300, D-306, D-308 | **SECONDHAND**, as relayed in the task brief and `KING-PLAN.md` | the established facts I was told not to re-derive | I did not open `DECISIONS.md` itself in this unit. Every number of mine is independently computed; where I agree with a D-entry I say so and that is **not** corroboration, because I did not read the entry |
| **I7** | `approx_secondary_structure` (a column of I1 and I2) | **not used** | **nothing** | **This is the retelling.** `features/annotate.py` lines 160–175 compute it from `phi_deg` and `psi_deg` by a two-box rule. It is phi and psi under another name, so using it to check a phi/psi rule would be one witness speaking twice (D-034). It is carried into `Q1-rama_rows.csv` as a column **so that a worker can see it and not use it**, and §4 of `Q1-rama_rule.md` uses UniProt's experimental annotation instead |

### Mechanical assertion that ran, and passed

`Q1-build_rama.py` checks the four genes whose screen numbering is not UniProt canonical (D-300)
against `features/reference_sequences.json` before anything else, and fails loudly on a mismatch:

| gene | expected sequence id | found | canonical flag | positions matching the reference sequence |
|---|---|---|---|---|
| BRCA1 | P38398-7 | P38398-7 | false | 1.000 |
| HNRNPU | Q00839-2 | Q00839-2 | false | 1.000 |
| NF1 | P21359-2 | P21359-2 | false | 1.000 |
| PELP1 | ENSP00000301396 | ENSP00000301396 | false | 1.000 |

A second, independent check ran at the same time: for all 19,578 missense rows, `ref_aa` was compared
to `sequence[position-1]` of the gene's own reference sequence. **0 mismatches.**

**What these two checks do NOT cover.** They prove the *screen table* and the *reference sequence*
agree. They do not prove the AlphaFold model was fetched under the same isoform — a model fetched
under the canonical accession for those four genes would shift every residue number silently, and
that is an assertion the skill must carry (Q5's deliverable), not one I ran. They also say nothing
about the UniProt **experimental secondary structure** annotations for those four genes, which are
numbered against whatever construct the depositing crystallographer solved.

---

## 3. Column provenance for `Q1-rama_table.csv`

2,535 rows. One row per `(ref_aa, next_is_pro, phi_bin, psi_bin)` that occurs at a measured missense
position. **Not** a full 180×180 grid: a grid would be a table about the contours, and this is a
table about our screen. The grid is reproducible from the six source files by
`Q1-rama_contours.py` at any time.

| column | source | computed or observed |
|---|---|---|
| `ref_aa` | I2 `ref_aa` | observed (the screen's own call) |
| `next_is_pro` | I3, `sequence[position] == 'P'` | observed (sequence), **derived** |
| `phi_bin`, `psi_bin` | I1 `phi_deg`/`psi_deg`, snapped to the 2° bin centre the data files use (odd integers, wrapping) | **COMPUTED from a PREDICTED structure** |
| `ref_category` | E5 precedence applied to `ref_aa` and `next_aa` | derived |
| `ref_call` ∈ {F, A, O} | E1 density at that bin, thresholded by E5 | derived from E1 (experimental library) × I1 (predicted angles) |
| `ref_density` | E1, the raw density value, 6 significant figures | E1 |
| `n_missense_rows` | count of I2 rows falling in this key | observed count |
| `call_<AA>` for the 16 installable amino acids | E5 precedence for that amino acid, then E1 density, then E5 threshold | derived. **Degenerate**: identical across all 16 in 2,145 of 2,535 rows; two-valued in 390, where the dissenter is always isoleucine |
| `density_<AA>` | E1 | E1 |
| `category_<AA>` | E5 precedence | derived |

**Why `next_is_pro` is in the key.** The brief asks for one row per (reference residue, phi bin, psi
bin). The physics will not fit that key: when residue *i*+1 is a proline, the ring ahead distorts
residue *i*'s allowed region, and MolProbity scores it on a different plot entirely. 237 of the 2,535
keys are pre-proline. Leaving the flag out would have silently merged two different physical
situations into one row.

**The 16 amino acids** are exactly the distinct `alt_aa` values over the 19,578 missense rows:
C, D, E, F, H, I, K, L, M, N, Q, R, S, T, W, Y. Alanine, glycine, proline and valine appear **0**
times each (measure: distinct `alt_aa` over those rows) — reproducing D-306. Proline cannot be made
by a cytosine editor at all (a proline codon is CCN); valine can be (GCN→GTN) and is absent for a
different reason, that the guide library barely targets alanine codons.

## 4. Column provenance for `Q1-rama_rows.csv`

19,578 rows, one per missense row of I2, in the same order. Columns `gene` … `uniprot_accession`
are carried from I2 and I1 unchanged. Added columns:

| column | meaning |
|---|---|
| `phi`, `psi`, `plddt`, `rsa` | from I1, joined on (gene, position). Empty for 2,088 rows |
| `next_aa`, `next_is_pro` | from I3 |
| `ref_cat`, `ref_call`, `ref_density` | the reference residue's own plot, call and density |
| `alt_cat`, `alt_call`, `alt_density` | the installed residue's plot, call and density, **at the unchanged backbone angles** |
| `verdict` | `"<ref_call>-><alt_call>"`, or `NO_GEOMETRY` for the 2,088 rows with no phi/psi |
| `exp_ss` | the first of Helix / Beta strand / Turn present in UniProt's **experimental** feature list at that position; empty for 68.2% of geometry-carrying rows |
| `approx_secondary_structure` | **present so a reader can see it and not use it.** It is phi/psi retold (I7) |
| `lfc_mean`, `n_guides` | carried for the worker. **Unused in this unit** |

`verdict` census over all 19,578 rows: F→F 12,850 · O→O 1,163 · A→A 1,081 · F→A 643 · O→F 552 ·
F→O 516 · A→O 307 · A→F 240 · O→A 138 · NO_GEOMETRY 2,088.

---

## 5. Files this queen wrote

All in `aiscientist/track1-firstprinciples/`:

| file | what it is |
|---|---|
| `Q1-rama_table.csv` | the deliverable table, 2,535 rows (945 KB) |
| `Q1-rama_rows.csv` | per-missense-row calls, 19,578 rows (2.8 MB) |
| `Q1-rama_rule.md` | the swept rule, the confounds, and what it cannot say |
| `Q1-inputs.md` | this file |
| `Q1-SPEC.md` | what a worker implements |
| `Q1-rama_sweeps.json` | every sweep cell and per-gene table, machine-readable |
| `Q1-diagnostics.json` | the seven checks of §2a, §4, §5, §6, §7 |
| `Q1-fetch_contours.py` | downloads and checksum-verifies the six contour tables |
| `Q1-rama_contours.py` | the parser, the category precedence, the threshold call |
| `Q1-build_rama.py` | builds the two CSVs and the sweeps |
| `Q1-diagnostics.py` | the checks |

**Contour tables are NOT in the repository.** They live in `C:\Temp\ffff-track1\rama\` (3.6 MB of
downloaded data; D: has 3.9 GB free), and every script that reads them takes the directory as an
argument and runs under `python -P`, so that directory is never on `sys.path`. SHA-256, first 32 hex
characters, as fetched 2026-12-02:

```
CCDBC6A201CA2510119E77B0DD169CA2   891343  rama8000-general-noGPIVpreP.data
89C75A5AC036FF3309C51B46A2412F30   946529  rama8000-gly-sym.data
092B4C0BCD2FE846A063000C83D13CBE   308700  rama8000-transpro.data
143A3004668BAEFAF6749BD9C2ACBE82   214777  rama8000-cispro.data
1CC10B92911D47CA775F0A8131A029B4   574864  rama8000-prepro-noGP.data
567E1318128A50B8F44362427BF717D5   704470  rama8000-ileval-nopreP.data
```

A mismatch means the upstream table changed. That is **not** a bug to work around: a contour is a
density estimate over a particular library, so a new table is a new claim, and `Q1-fetch_contours.py`
exits non-zero rather than let it through quietly.

---

## 6. Resource and box discipline

- Resource guard checked at the start of this unit and again between units: **WARN** both times
  (ram_free 23.9 GB / 19%, cpu 46–49%, C: 24.8 GB free, D: 3.9 GB free, 57 Claude processes). Under
  the standing rule, research proceeds in reduced mode at WARN: one unit at a time, each saved to
  disk. Nothing here was heavy — the largest download was 3.6 MB and the largest computation was a
  32,400-bin sweep over six tables.
- `ffff-proto5` was not read, scored against, or tuned on. Its `private/` was not opened. No
  validation box exists yet, so **no score of any kind is reported** and none should be inferred.
