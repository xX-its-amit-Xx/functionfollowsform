# Why is the interface feature only 1.15x enriched? Three explanations, two testable.

## The explanations

**A. Power.** 80.5% of labels rest on a single guide RNA, so label noise suppresses every
feature-to-outcome association. (Mine.)

**B. Monomer blindness.** Burial computed on a single-chain AlphaFold model is blind by
construction to interface residues: such a residue is exposed when the protein sits alone and
becomes buried only once the partner arrives. (Mine.)

**C. Composition.** Interfaces are simply a minority lethality route, and the dominant one is
destabilisation - the protein losing its fold and being degraded. (ffff-cases, from MaveDB's
measured paired abundance and activity assays for KRAS: 807 destabilised-or-degraded against 65
lost-interface-with-a-named-partner, about 12 to 1.) On this account my measurement is right and
my **expectation** was wrong.

## What separates A from C

They predict opposite things about the rest of the feature table, which is what makes this a test
rather than a preference:

- If **power** explains it, noise suppresses everything equally, so destabilisation features
  should be about as weak as the interface feature - roughly 1.15x too.
- If **composition** explains it, destabilisation features should be clearly **stronger** than
  1.15x while the interface feature stays weak. The weakness would be specific to interfaces,
  not general to the data.

The destabilisation proxies are physical, not fitted: bulk forced into a packed core, a polar
group buried in a greasy interior, a proline put into a helix or strand (its ring cannot adopt the
backbone angles those demand, and it has no amide hydrogen to donate, so it breaks the regular
hydrogen-bond ladder), a buried glycine lost. Each makes the folded state less favourable, so the
protein spends more time unfolded and the cell's quality control degrades it - which is exactly
why it registers as reduced **abundance** in the assays ffff-cases used.

## Enrichment among fatal missense changes (2181 fatal, 11878 non-fatal)

| probe | mechanism class | fatal | non-fatal | enrichment | z |
|---|---|---|---|---|---|
| `destab_buried_bulk_ge_40A3` | destabilisation | 340 (15.59%) | 1116 (9.40%) | **1.66x** | +8.73 |
| `destab_buried_bulk_ge_60A3` | destabilisation | 220 (10.09%) | 557 (4.69%) | **2.15x** | +10.14 |
| `destab_buried_polar_introduced` | destabilisation | 128 (5.87%) | 305 (2.57%) | **2.29x** | +8.20 |
| `destab_proline_into_helix_or_strand` | destabilisation | 0 (0.00%) | 0 (0.00%) | **-** | - |
| `destab_buried_glycine_lost` | destabilisation | 110 (5.04%) | 373 (3.14%) | **1.61x** | +4.49 |
| `destab_any_of_the_above` | destabilisation | 363 (16.64%) | 1279 (10.77%) | **1.55x** | +7.85 |
| `iface_biological` | lost interface | 257 (11.78%) | 1217 (10.25%) | **1.15x** | +2.15 |
| `iface_biological_and_exposed` | lost interface | 125 (5.73%) | 652 (5.49%) | **1.04x** | +0.45 |
| `iface_ligand_or_metal` | lost cofactor | 62 (2.84%) | 244 (2.05%) | **1.38x** | +2.32 |
| `control_tool_contact_only` | NEGATIVE CONTROL (should be <1) | 2 (0.09%) | 62 (0.52%) | **0.18x** | -2.74 |
| `control_exposed_unannotated` | NEGATIVE CONTROL (should be <=1) | 84 (3.85%) | 863 (7.27%) | **0.53x** | -5.85 |
| `destab_proline_introduced_any` | destabilisation (UNREACHABLE: see note) | 0 (0.00%) | 0 (0.00%) | **-** | - |

## ffff-cases's cheap test for B: do cleaner labels let structural quality predict?

| subset | pairs | mean MCC | structural quality vs MCC |
|---|---|---|---|
| missense, all labels | 123 | 0.0906 | rho = +0.075 (t = 0.829, n = 123) |
| missense, >=2 guides (cleaner labels) | 7 | 0.1983 | rho = +0.874 (t = 4.019, n = 7) |

## What it says: the two puzzles have DIFFERENT answers

### The interface weakness is composition, not power. ffff-cases is right and I was wrong.

Label noise does **not** suppress everything equally, which is what my power argument required.
In the very same rows, with the very same single-guide labels, destabilisation probes reach
**2.15x** (buried bulk >= 60 cubic angstrom, z = +10.14) and **2.29x** (a polar group buried in
the greasy core, z = +8.20), while the interface probe sits at 1.15x. **The weakness is specific
to interfaces, not general to the data**, so explanation A cannot account for it and explanation
C can.

This independently reproduces ffff-cases's MaveDB finding by a completely different route. They
measured 807 destabilised-or-degraded against 65 lost-interface variants in KRAS using paired
abundance and activity assays - a 12:1 ratio from direct measurement. I get the same ordering
from physical features against base-editing lethality in 47 genes. Two datasets, two methods,
same conclusion: **destabilisation is the dominant lethality route in this panel and lost
interfaces are a minority one.** My measurement was right; my expectation was wrong.

The sharpest single number is `iface_biological_and_exposed` at **1.04x (z = +0.45)** - nothing at
all. That probe is the most specific possible test of the monomer argument, since it selects
exactly the residues a monomer burial rule misreads: at a real interface yet exposed when the
protein sits alone. If lost interfaces were a major route, that is where it would show. It does
not. So explanation B is weakened too, on its own most favourable test.

### The structural-quality puzzle IS power, which was a different question all along

Why structural quality fails to predict baseline performance is a separate puzzle from why the
interface feature is weak, and I had been treating them as one. On cleaner labels the
association appears: rho goes from **+0.075 (n = 123) to +0.874 (t = 4.02, n = 7)** on changes
measured by two or more guides. Better-modelled proteins DO score better once the labels are
good enough to see it. **n = 7 makes this fragile and it must not be quoted as established**,
but it is the predicted direction and it was ffff-cases's own suggested test.

### Both negative controls pass, with real members

- Residues contacted **only** by a crystallisation antibody: **0.18x (z = -2.74)**.
- Exposed, unannotated, non-interface residues: **0.53x (z = -5.85)**, on 84 fatal against 863
  non-fatal, so the control has substance.

My first version of that second control asked for residues with no UniProt feature type at all.
That matched 96 of 19,578 missense rows and returned 0/0, and I nearly reported the empty result
as a passing control. The reason is that `Chain` is annotated on essentially every residue and
only means "part of the mature protein". **A control with no members tests nothing**, and an
empty control is easy to mistake for a clean one. Fixed by excluding the feature types that carry
no functional information.

### A mechanism this data cannot test at all

**Proline is never introduced: 0 of 19,578 missense rows**, while 2,646 rows LOSE a proline. This
is forced by the chemistry of the editor, not an accident of sampling. A proline codon is CCN, so
making one requires a cytosine in the first position - and a cytosine base editor only ever
destroys cytosines (C to T), never creates them. The same logic removes alanine (GCN), glycine
(GGN) and valine (GTN): **only 16 of the 20 amino acids are ever introduced in this dataset.**
So "a proline put into a helix, breaking the hydrogen-bond ladder" is a real and important
destabilisation mechanism that **cannot be tested with these screens at all** - the same class of
limitation as D-015's charge flips and D-015-addendum's G->W. It belongs in that list.

