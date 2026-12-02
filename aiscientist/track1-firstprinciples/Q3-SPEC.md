# Q3 worker spec — `beta_branch_helix` feature module and the secondary-structure element provider

Track 1 (data-agnostic first principles), queen question Q3. Written 2026-12-02.
Read `Q3-branch_rule.md` section "Verdict first" before writing code: **the beta-branch rule is a
negative result and must be shipped as a labelled, low-weight, abstaining feature, not as a predictor.**
The valuable artifact is the **element provider** in part A. Part B is the branch feature, built so that
the king can see its weight and switch it off. Part C is the control that must run.

Nothing here requires reading `ffff-proto5/private/`. Do not read it.

---

## Part A — `ss_elements`: the experimentally observed secondary-structure provider

### A.1 Purpose
Supply, for any (UniProt accession, canonical position): whether that residue sits inside an
**experimentally observed** helix, beta strand or turn; the element's start, end and length; and the
distance to the nearer end. "Experimentally observed" means a UniProt sequence feature whose evidence
code is `ECO:0007829` with source `PDB` — transferred by a curator from a structure in the Protein Data
Bank. This is the independent structural witness that `approx_secondary_structure` is not:
`features/annotate.py` lines 160-175 compute that column from the backbone dihedral angles phi and psi
by a two-box rule, so it is phi and psi under another name.

### A.2 Inputs
| input | path / source | notes |
|---|---|---|
| curated element table | `aiscientist/track1-firstprinciples/Q3-secondary_structure_elements.csv` | 1,571 rows, already fetched. Columns: `gene, uniprot_accession, screen_numbering_is_canonical, element_type, start, end, length, evidence_codes, evidence_sources, description`. |
| refresh script | `aiscientist/track1-firstprinciples/scripts/q3_fetch_elements.py` | `python -P q3_fetch_elements.py <repo_root> <outdir>`. Re-fetches `https://rest.uniprot.org/uniprotkb/<acc>.json` for every accession in `features/cache/*.json`, caches each record, re-emits `elements.csv`. Send no identifying information in the request; a generic User-Agent only. |
| position mapping | `features/residue_features.csv` column `canonical_position` | **Always** intersect on `canonical_position`, never on `position`. Four genes are not UniProt canonical (BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396; D-300) and the shift is real: NF1 screen 1928 maps to canonical 1949, PELP1 screen 224 to canonical 174. |

### A.3 Output contract
```
get_element(accession: str, canonical_position: int, element_type: str) ->
  { "in_element": bool,
    "start": int | None, "end": int | None, "length": int | None,
    "end_distance": int | None,          # min(pos-start, end-pos); 0 = terminal residue
    "evidence": "ECO:0007829/PDB" | None,
    "observed": True,                    # never "predicted"
    "coverage_status": "observed" | "no_element_at_position" | "accession_has_no_elements" }
```
`coverage_status` is mandatory and must be surfaced to the caller. **`no_element_at_position` means
unobserved, not unstructured.** Six of 47 accessions have no element at all; 2,297 of the 3,659
isoleucine-introducing rows have no observed assignment.

If a residue falls in more than one element of the requested type, return the element giving the
**largest** `end_distance` (the most interior placement), and set `n_elements_at_position`.

### A.4 Acceptance tests (must all pass)
1. **Reproduction check.** Intersecting `canonical_position` with the element table reproduces the
   repository's own `uniprot_feature_types` "Helix" flag on all 19,578 missense rows with **zero**
   disagreements in both directions. Assert exactly zero. (Reference implementation:
   `scripts/q3_rule.py`, key `element_table_vs_repo_helix_column` in `Q3-branch_rule_results.json`.)
   State in the test's own docstring what it does not cover: it checks my intersection against
   `annotate.py`'s intersection of the *same* UniProt records; it does not validate UniProt's
   boundaries, and it does not test helix fraying at the ends.
2. **Counts.** 1,571 elements; 798 Helix, 599 Beta strand, 174 Turn; 41 of 47 accessions carry at least
   one; helix length median 8, minimum 3, maximum 65.
3. **Isoform spot checks.** `NF1 screen 1928 -> canonical 1949 -> Helix 1939-1949, end_distance 0`;
   `NF1 screen 739 -> canonical 739 -> Helix 735-745, end_distance 4`;
   `PELP1 screen 224 -> canonical 174 -> Helix 172-176, end_distance 2, length 5`.
4. **Evidence is uniform.** All 1,571 rows carry `ECO:0007829` and source `PDB`; fail loudly if a
   refresh introduces any other code, because a non-PDB code would make `observed: True` false.

---

## Part B — `beta_branch_helix`: the feature, shipped with its own negative result

### B.1 The rule, exactly
```
BETA_BRANCHED = {"I", "V", "T"}
MIN_ELEMENT_LENGTH = 6        # an alpha-helix needs ~1.5 turns before an i -> i+4 H-bond exists
MIN_END_DISTANCE   = 2        # the first/last turn has no partner backbone to H-bond to

fires(row) :=
      row.alt_aa in BETA_BRANCHED
  and row.ref_aa not in BETA_BRANCHED          # a TRUE branch introduction
  and ss_elements.get_element(row.acc, row.canonical_position, "Helix").in_element
  and element.length      >= MIN_ELEMENT_LENGTH
  and element.end_distance >= MIN_END_DISTANCE
```
`MIN_ELEMENT_LENGTH` and `MIN_END_DISTANCE` are **fixed from geometry and must not be re-tuned.** The
50-cell sweep in `Q3-branch_rule_results.json` key `sweep` shows every setting gives a standalone
Matthews correlation coefficient (MCC) between 0.007 and 0.029; there is no choice in the sweep worth
making, and choosing one would be tuning on a panel that contains the test box (part D).

The graded companion feature, for callers that want a continuous term instead of a flag:
```
helix_propensity_penalty(row) :=
    ddG_helix(alt_aa) - ddG_helix(ref_aa)   if the residue is in a Helix element with end_distance >= 2
    0.0                                      otherwise
```
with `ddG_helix` read from `Q3-propensity_table.csv`, rows where `scale == "helix"` and
`numeric_source == "AAindex ONEK900102"`. Units kcal/mol, glycine = 0.00, **more negative = more
helix-stabilising**, so a positive penalty means the substitution makes the helix harder to form.
**Never average the helix and sheet columns**; they are different experiments in different hosts with
different zeroes (`Q3-propensity_sources.md` section 2).

### B.2 Mandatory metadata on every output
```
{ "feature": "beta_branch_helix",
  "fires": bool,
  "value": 0.0 | 1.0,
  "propensity_penalty_kcal_per_mol": float,
  "propensity_source": "O'Neil & DeGrado, Science 250:646-651 (1990), PMID 2237415",
  "propensity_read_method": "SECONDHAND (AAindex ONEK900102); primary paper NOT-OPENED",
  "propensity_host_system": "designed non-covalent alpha-helical coiled-coil dimer, solvent-exposed guest site, aqueous",
  "structure_label": "observed",            # from Part A; the PREDICTED AlphaFold model supplies rsa/plddt instead
  "scale_disagreement": true,               # for M->I and A->I: see B.3
  "measured_increment_mcc": 0.0024,
  "measured_increment_comparator": "buried_bulk + rsa + volume_delta, grouped 5-fold CV by gene, same-budget threshold, 19578 missense rows",
  "verdict": "NEGATIVE - not robust; see Q3-branch_rule.md",
  "abstain_reason": str | None }
```
`verdict` must be carried through to any explanation the agent emits. A skill that reports this
feature's firing without reporting `verdict` and `measured_increment_mcc` is non-compliant.

### B.3 Abstain conditions (return `fires: false` with an `abstain_reason`)
1. `coverage_status != "observed"` — no PDB-evidenced element at the position.
2. `row.n_guides == 1` **and** the row is not fatal. The assay is one-sided (D-045): with one guide RNA
   and no editing-success readout, a near-zero log fold change cannot be told apart from "never
   edited", at an editing-failure rate of roughly a third. **All 72 rows the rule fires on have a
   single guide.** The feature may be *computed* for them but must not be reported as evidence that the
   substitution is tolerated.
3. `ref_aa == "M"` **and** the caller asked for a mechanism attribution. 456 of the 468
   branch-introducing rows are methionine to isoleucine. Methionine has a long flexible unbranched
   sulfur-terminated side chain and is often a buried packing filler, so "gained a beta branch",
   "lost a sulfur" and "lost a flexible plug" cannot be told apart in this panel. Emit the mechanism as
   `"beta-branch introduction OR methionine-specific loss (indistinguishable in this panel)"`.
4. `ref_aa == "M"` or `"A"` and the alternative is isoleucine: the two propensity scales disagree in
   **sign** (O'Neil & DeGrado +0.27 kcal/mol for M to I, Koehl & Levitt -0.17; +0.54 against -0.22 for
   A to I). Set `scale_disagreement: true` and do not state a direction.

### B.4 Acceptance tests
| test | expected |
|---|---|
| rows where the rule fires, over the 47-gene panel | **72**, in **10** genes, **12** distinct protein changes |
| fatal rows among them | **18** (25.00%) |
| the 12 changes | TFRC M436I, BAX M20I, NF1 M739I, NF1 M2361I, KPNB1 M146I, KPNB1 M388I, NUDT5 A184T, PIK3CA M164I, EEF2 M256I, ERBB2 M953I, FAS M240I, NRAS M72I |
| true beta-branch introduction rows, whole panel | **468** (456 M to I + 12 A to T), 47 fatal, 10.04% |
| rows with alternative = isoleucine | **3,659**, of which **3,203 were already beta-branched** |
| rows where the alternative is valine | **0** — assert this, and assert the rule can never be checked in reverse |
| increment, `base3` to `base3 + rule` | 0.0336 to 0.0360 |
| increment, `base3` to `base3 + helix-interior indicator` | 0.0336 to 0.0602 |

---

## Part C — the control that must run before any claim, and the candidate worth more

### C.1 The two robustness checks that failed, reimplemented as regression tests
A future change that makes either of these pass is a change to be inspected, not celebrated.
```
leave_one_gene_out(matched_ratio):
   drop TFRC -> 1.18        # from 1.60 with all genes
   drop BAX  -> 1.23
```
```
beta_strand_control(same gate, Beta strand elements, end_distance >= 2, length >= 4):
   branch introduced     24 rows,  9 fatal, 37.50%,  4 distinct changes, 2 with a fatal row
   not introduced       624 rows, 89 fatal, 14.26%
   ratio 2.63 - HIGHER than the helix ratio
```
The strand control is the decisive one. The mechanism (a beta branch colliding with a **coiled**
backbone, `Q3-propensity_sources.md` section 1) cannot operate in an extended strand, and Kim & Berg's
experimental sheet scale makes isoleucine the most sheet-favouring of all twenty amino acids
(-0.56 kcal/mol, glycine = 0.00). A rule that fires at least as well where its own physics does not
apply is measuring structural context, not propensity. **The test asserts the ratio in strands is not
materially below the ratio in helices; if someone "fixes" the rule so that it is, check whether they
tuned it.**

### C.2 The candidate the king should actually fund: `in_observed_helix_interior`
A single indicator — *is this residue inside a PDB-evidenced helix, at least two residues from either
end* — is worth **+0.0266 MCC** on top of `base3` (0.0336 to 0.0602), eleven times the beta-branch
rule's +0.0024. It knows nothing about branching.

**It is not yet a finding and must not be shipped as one.** Build it, then run the control that decides
it:
- The fired set differs from the rest on predicted RSA (0.199 against 0.440) and pLDDT (95.3 against
  69.0). Match on both and re-measure.
- The feature is partly "was this residue in a region somebody could crystallise". That is a selection
  variable. D-038 and D-040: every per-gene criterion in this project turned out to be downstream of
  protein length, and nine confident conclusions were retracted as selection or composition artefacts.
  **Required control: a structural-coverage-matched comparison** — within each gene, compare residues
  inside observed elements against residues in the same gene with equal predicted RSA and pLDDT but no
  observed element. If the increment survives that, it is physics. If it does not, it is coverage.
- Report per-gene counts with each gene's fatal-call count beside it. Do not report a pooled number
  alone.

---

## Part D — failure modes, each with what to do

| failure mode | detection | what to do |
|---|---|---|
| **Intersecting on `position` instead of `canonical_position`.** | NF1, BRCA1, PELP1 and HNRNPU element hits change; the Part A test 1 reproduction check breaks. | Always use `canonical_position`. The reproduction check catches it. |
| **Treating `approx_secondary_structure` as an independent witness.** | The same rule on the dihedral basin gives 216 rows, 26 fatal, **12.04%** — no enrichment against the 11.99% base rate. | Never key a propensity feature on that column. It is phi and psi renamed. |
| **Proline acquiring a propensity of exactly 0.0.** | AAindex `KOEP990101`/`KOEP990102` print `0.` in the proline slot while the entry's journal line says "(Pro missing)" / "(Pro!)". | `Q3-propensity_table.csv` already writes those cells empty. Any re-parse must read the journal line. Proline is never introduced anyway: 0 of 19,578 rows, because a proline codon is CCN and a cytosine-to-thymine editor cannot create a cytosine (D-015, D-020). |
| **Averaging helix and sheet columns.** | A single `propensity` column appears. | Reject. Different hosts, different assays, different zeroes. |
| **Calling the AlphaFold-derived burial "observed".** | `structure_label` says anything but `predicted` for `rsa`/`plddt`. | `rsa` and `plddt` come from a **predicted** model; only the element assignment is observed. Two different labels in the same row. |
| **Reporting the 54 non-fatal fired rows as 54 tolerated substitutions.** | Any output that says "tolerated" without `abstain_reason`. | One-sided assay, single guide, D-045. They are uninformative, not negative. |
| **Tuning any constant against the panel.** | A sweep's argmax appears in code. | 39 of the 47 panel genes are exactly `ffff-proto5`'s 39 genes, so the panel is a **superset of the test box**. The eight panel genes not in proto5 (ELOF1, HPRT1, KRAS, MCL1, PSMA6, RPS20, SNRPD1, SOX10) carry only **18** branch-introducing rows with **0** fatal calls — 18 rows at a 10% base rate expects 1.8, so that zero is a property of the sample size and carries no information. Constants stay fixed from geometry until `ffff-val` exists. |
| **UniProt refresh changes the element table under you.** | Counts differ from Part A test 2. | Pin the committed `Q3-secondary_structure_elements.csv` as the default; a refresh writes a new dated file and the count change is recorded as a decision, not silently adopted. |
| **Network fetch leaks project information.** | Any request carrying a gene list, a user name or a path. | One accession per request to `rest.uniprot.org`, generic User-Agent, nothing else. |

---

## Part E — file inventory

| file | what it is |
|---|---|
| `Q3-propensity_table.csv` | 80 rows = 20 amino acids x 4 scales. Columns: value, units, reference residue, sign convention, measurement type, **host system**, primary authors / citation / DOI / PMID, numeric source, read method for the numbers, read method for the primary paper, beta-branched flag. **No blended column.** |
| `Q3-propensity_sources.md` | provenance, read methods, the mechanism explained to the molecule, and what the data cannot support. |
| `Q3-secondary_structure_elements.csv` | 1,571 PDB-evidenced Helix / Beta strand / Turn elements over 47 accessions. |
| `Q3-branch_rows.csv` | 19,578 missense rows with element geometry, end distances, all four propensity deltas, the baseline buried-bulk term, the branch flags, `lfc_mean` and the fatal label. |
| `Q3-branch_rule.md` | the rule, the sweeps, the matched comparisons, the increment analysis, the beta-strand control, and what it cannot say. |
| `Q3-branch_rule_results.json` | strata, 50-cell sweep, increment tables, confound lists, scale disagreement, held-out strata. |
| `Q3-matched.json` | matched denominators, per-gene fired-set breakdown, leave-one-gene-out. |
| `Q3-discriminate.json` | the test that separates geometry from a substitution-type indicator. |
| `Q3-strand_control.json` | the beta-strand control of part C.1, with its own reading. |
| `scripts/q3_strand_control.py` | the beta-strand control. |
| `scripts/q3_fetch_elements.py` | UniProt element fetcher. |
| `scripts/q3_counts.py` | class structure counts. |
| `scripts/q3_rule.py` | row table + sweep + increment. |
| `scripts/q3_matched.py` | matched comparison, per-gene, leave-one-gene-out. |
| `scripts/q3_discriminate.py` | geometry versus type indicator. |
| `scripts/q3_build_table.py` | re-fetches, re-parses and verifies the propensity table (80 of 80 values match). |
| `scripts/aaindex_*.txt` | the four AAindex entries verbatim, as read. |

Every script runs as `python -P <script> <args>` from a directory other than the data directory.
