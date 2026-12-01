# Interface residues from experimental complexes

**The column the brief warned might not be fillable. It is fillable, and it matters more than
any other feature here.**

## Why a monomer model cannot answer this

An AlphaFold model contains one chain and no partner. A residue at a protein-protein interface is
therefore modelled as it looks alone: sticking out into solvent. It becomes buried only when the
partner arrives, against the partner's surface rather than its own protein's core. So a burial
rule computed on a monomer calls an interface residue *exposed, unconstrained, probably
tolerant* - the opposite of the truth, when that residue may be the one holding an essential
complex together. The feature is not weak there, it is **blind by construction**, and no gain in
model confidence can repair it (D-304). Only a structure containing the partner can.

STRING gives binding partners but not which residues touch, which is why the brief flagged this
column as possibly unfillable. The route that works is PDBe's aggregation of experimentally
observed contacts, mapped back onto the UniProt sequence per partner - so the numbering arrives
in the coordinate system already reconciled in D-300, and the evidence is a measured structure
rather than a prediction.

## Two distinctions the data forces

**Self versus other.** A protein's largest partner is often itself. For FAS that is real biology:
death domains oligomerise, and the death-inducing signalling complex is built from many copies. A
self-interface is a genuine interface but answers a different question, so it is counted
separately rather than merged.

**Biological partner versus crystallisation tool.** Antibody Fab fragments, nanobodies and
maltose-binding-protein fusions appear as partners because they were used to make the protein
crystallise or to stabilise it for imaging. The contact is real; the partnership is not. These are
flagged and excluded from the biological-interface column, but still reported - a residue an
antibody binds is usually genuinely exposed, which is itself informative.

## Coverage of our measured positions

Measure: a measured screen position whose UniProt-canonical equivalent is listed by PDBe as contacting that partner class in at least one experimentally determined structure

- Measured screen positions: **3552**
- At a **biological** protein-protein interface: **406** (11.4%)
- At a **self** (homo-oligomeric) interface: **219** (6.2%)
- At a ligand or cofactor site: **130** (3.7%)
- At a metal or ion site: **62** (1.7%)
- Genes with no PDB partner data at all: **6** (HNRNPU, PAX8, PEX10, PEX6, SLC25A28, SOX10)

## Per gene

| gene | accession | biological partners | self | tool | measured positions | at bio interface | at self interface | at ligand | at metal |
|---|---|---|---|---|---|---|---|---|---|
| ARNT | P27540 | 7 | 1 | 0 | 113 | 19 | 5 | 1 | 1 |
| BAK1 | Q16611 | 16 | 1 | 3 | 26 | 6 | 19 | 2 | 3 |
| BAX | Q07812 | 10 | 1 | 5 | 33 | 10 | 24 | 2 | 2 |
| BCL2L1 | Q07817 | 19 | 1 | 0 | 35 | 15 | 19 | 15 | 10 |
| BCL2L2 | Q92843 | 1 | 1 | 0 | 26 | 4 | 7 | 8 | 0 |
| BRCA1 | P38398 | 15 | 1 | 0 | 141 | 5 | 0 | 1 | 5 |
| BRCA2 | P51587 | 7 | 1 | 0 | 187 | 10 | 1 | 0 | 0 |
| CD33 | P20138 | 0 | 1 | 2 | 57 | 0 | 3 | 11 | 0 |
| CD81 | P60033 | 1 | 1 | 2 | 26 | 1 | 5 | 3 | 0 |
| CUL3 | Q13618 | 20 | 1 | 0 | 50 | 16 | 1 | 0 | 0 |
| EEF2 | P13639 | 5 | 0 | 0 | 125 | 8 | 0 | 3 | 0 |
| ELOF1 | P60002 | 6 | 0 | 0 | 10 | 3 | 0 | 0 | 1 |
| ERBB2 | P04626 | 11 | 1 | 7 | 217 | 28 | 12 | 9 | 6 |
| FAS | P25445 | 2 | 1 | 2 | 24 | 3 | 3 | 0 | 0 |
| FBXO42 | Q6P3S6 | 3 | 0 | 0 | 124 | 8 | 0 | 0 | 0 |
| FOXA2 | Q9Y261 | 1 | 0 | 0 | 74 | 3 | 0 | 0 | 2 |
| HNRNPU | Q00839 | 0 | 0 | 0 | 87 | 0 | 0 | 0 | 0 |
| HPRT1 | P00492 | 1 | 1 | 0 | 21 | 1 | 9 | 2 | 0 |
| HRAS | P01112 | 14 | 1 | 2 | 32 | 16 | 15 | 15 | 15 |
| ICAM1 | P05362 | 4 | 1 | 3 | 102 | 14 | 1 | 7 | 2 |
| KPNB1 | Q14974 | 12 | 0 | 0 | 80 | 23 | 0 | 0 | 0 |
| KRAS | P01116 | 40 | 1 | 3 | 7 | 5 | 4 | 6 | 4 |
| MCL1 | Q07820 | 12 | 1 | 2 | 62 | 6 | 6 | 3 | 2 |
| MED12 | Q93074 | 5 | 0 | 0 | 300 | 25 | 0 | 0 | 0 |
| NF1 | P21359 | 2 | 1 | 0 | 223 | 5 | 16 | 4 | 2 |
| NF2 | P35240 | 2 | 1 | 0 | 59 | 2 | 17 | 5 | 0 |
| NFE2L2 | Q16236 | 5 | 0 | 0 | 50 | 2 | 0 | 0 | 0 |
| NRAS | P01111 | 8 | 1 | 0 | 18 | 5 | 3 | 8 | 0 |
| NUDT5 | Q9UKK9 | 1 | 1 | 0 | 16 | 0 | 6 | 5 | 3 |
| PAX8 | Q06710 | 0 | 0 | 0 | 78 | 0 | 0 | 0 | 0 |
| PELP1 | Q8IZL8 | 4 | 1 | 0 | 218 | 23 | 13 | 0 | 0 |
| PEX10 | O60683 | 0 | 0 | 0 | 49 | 0 | 0 | 0 | 0 |
| PEX6 | Q13608 | 0 | 0 | 0 | 181 | 0 | 0 | 0 | 0 |
| PIK3CA | P42336 | 9 | 1 | 0 | 93 | 24 | 3 | 16 | 1 |
| PMAIP1 | Q13794 | 1 | 0 | 0 | 6 | 1 | 0 | 0 | 0 |
| POLR1C | O15160 | 10 | 0 | 0 | 46 | 21 | 0 | 0 | 0 |
| PSMA6 | P60900 | 26 | 0 | 0 | 10 | 8 | 0 | 0 | 0 |
| RNH1 | P13489 | 3 | 1 | 0 | 71 | 10 | 7 | 0 | 0 |
| RPS20 | P60866 | 5 | 0 | 0 | 2 | 2 | 0 | 0 | 0 |
| SF3B1 | O75533 | 31 | 0 | 0 | 120 | 45 | 0 | 0 | 0 |
| SLC25A28 | Q96A46 | 0 | 0 | 0 | 54 | 0 | 0 | 0 | 0 |
| SNRPD1 | P62314 | 14 | 0 | 0 | 5 | 5 | 0 | 0 | 0 |
| SOX10 | P56693 | 0 | 0 | 0 | 66 | 0 | 0 | 0 | 0 |
| STEAP3 | Q658P3 | 0 | 1 | 0 | 67 | 0 | 5 | 1 | 0 |
| TFRC | P02786 | 7 | 1 | 1 | 52 | 8 | 6 | 3 | 3 |
| TNFSF10 | P50591 | 2 | 1 | 1 | 23 | 4 | 6 | 0 | 0 |
| YAP1 | P46937 | 9 | 1 | 0 | 86 | 12 | 3 | 0 | 0 |

Per-residue table: `features/interface_residues.csv`, in SCREEN numbering with the
canonical position beside it. Full partner and ligand lists: `features/interface_residues.json`.


---

## Does the interface feature actually separate fatal from non-fatal?

Adding interface data to the physics baseline moves mean missense MCC from **+0.0906 to
+0.0921**. That is not a null result, because it cannot be: only **11.4%** of measured positions
are at a biological interface, so a feature applying to a ninth of the rows cannot move a global
mean much even if it is perfectly right wherever it applies. The honest test is enrichment,
measured only on the rows the feature speaks about.

### all missense, scorable pairs — 2181 fatal, 11878 non-fatal

| feature | fatal | non-fatal | enrichment | z |
|---|---|---|---|---|
| `at_biological_interface` | 257 (11.78%) | 1217 (10.25%) | 1.15x | +2.15 |
| `at_self_interface` | 59 (2.71%) | 421 (3.54%) | 0.76x | -1.98 |
| `at_ligand_site` | 44 (2.02%) | 181 (1.52%) | 1.32x | +1.69 |
| `at_metal_or_ion_site` | 18 (0.83%) | 78 (0.66%) | 1.26x | +0.88 |
| `contacts_crystallisation_tool_only` | 2 (0.09%) | 62 (0.52%) | 0.18x | -2.74 |

### missense + confident structure (pLDDT>=70) — 1100 fatal, 5343 non-fatal

| feature | fatal | non-fatal | enrichment | z |
|---|---|---|---|---|
| `at_biological_interface` | 206 (18.73%) | 867 (16.23%) | 1.15x | +2.03 |
| `at_self_interface` | 45 (4.09%) | 303 (5.67%) | 0.72x | -2.11 |
| `at_ligand_site` | 31 (2.82%) | 164 (3.07%) | 0.92x | -0.44 |
| `at_metal_or_ion_site` | 18 (1.64%) | 66 (1.24%) | 1.32x | +1.07 |
| `contacts_crystallisation_tool_only` | 2 (0.18%) | 50 (0.94%) | 0.19x | -2.55 |

### stop-gains only (contrast, not a result) — 537 fatal, 1136 non-fatal

| feature | fatal | non-fatal | enrichment | z |
|---|---|---|---|---|
| `at_biological_interface` | 109 (20.30%) | 120 (10.56%) | 1.92x | +5.41 |
| `at_self_interface` | 38 (7.08%) | 53 (4.67%) | 1.52x | +2.03 |
| `at_ligand_site` | 28 (5.21%) | 47 (4.14%) | 1.26x | +0.99 |
| `at_metal_or_ion_site` | 7 (1.30%) | 25 (2.20%) | 0.59x | -1.25 |
| `contacts_crystallisation_tool_only` | 0 (0.00%) | 17 (1.50%) | 0.00x | -2.85 |

### What it says

**On missense the interface effect is real but small: 1.15x enrichment (z = +2.15), and the same
1.15x on the confident-structure subset.** Detectable, not decisive. Being at a known
protein-protein interface raises the chance a missense change is fatal by about a seventh.

**The negative control behaves exactly as it should, which validates the pipeline.** Residues
contacted ONLY by a crystallisation tool - an antibody Fab used to make the protein crystallise -
are strongly DEPLETED among fatal changes (0.18x, z = -2.74). That is the right direction: such a
residue is genuinely exposed, non-load-bearing surface. It confirms the biological-partner versus
laboratory-reagent distinction is doing real work rather than being bookkeeping.

**The stop-gain contrast is a trap and is reported only to disarm it.** Interface enrichment among
stop-gains is 1.92x (z = +5.41), far stronger than for missense - but a stop-gain's lethality
depends mostly on WHERE it truncates, and interface annotations exist only where a PDB structure
exists, which is in well-folded domains. So that 1.92x most likely measures "sits in a structured
region", not "sits at an interface". Quoting it as an interface effect would repeat the exact
error of D-304.

**Self-interfaces run the other way**: depleted among fatal missense (0.76x, z = -1.98). Worth
noting rather than explaining away - a plausible reading is that PDBe's self-contacts include
crystal-lattice packing between copies, which is not a functional oligomer, but that is a
hypothesis and not tested here.

**Conclusion for the box.** The interface column is correct, is the only structural evidence
available for BRCA2, and names the partner so a causal chain can say which contact is lost. But
it does NOT rescue the baseline, and the monomer-blindness argument (D-304) therefore remains a
mechanism-level explanation rather than a measured one: if lost interfaces were a major lethality
route in this panel, 1.15x is less than expected. Whether that is because interfaces genuinely
are not a major route here, or because 80.5% single-guide label noise swamps the effect, this
data cannot say.

