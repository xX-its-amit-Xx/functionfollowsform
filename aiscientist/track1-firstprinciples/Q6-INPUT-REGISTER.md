# Q6 — Input register entries for BOTH tracks

Written 2026-12-02 by Track 1 Queen Q6. This records a **declared dependency**: Track 3's
editing-propensity model takes its chemistry from Track 1 rather than deriving it. The reason this file
exists is D-034: *two agreeing estimates built the same way are one estimate.* If Track 1 and Track 3
later agree about which rows are unreliable, and Track 3's chemistry came from here, that agreement is one
witness speaking twice — and the only thing that makes it visible is a register entry on both sides.

All Q6 files live in `aiscientist/track1-firstprinciples/` (the Q6- naming rule). **Track 3's king must
paste entry B below into `aiscientist/track3-network/KING-PLAN.md`, in the "Input register" table.**
Q6 deliberately did not write into another track's directory.

---

## Entry A — for Track 1's input register

| input | what it is | who else uses it | shared? |
|---|---|---|---|
| `Q6-deaminase_preference.csv` + `Q6-deaminase_chemistry.md` | 25 curated claims about rAPOBEC1 and its homologs, from 6 papers and 2 primary databases, each with read method and section | **handed to Track 3 as its editing-propensity chemistry** | **Track 1 is the ORIGIN. Not shared input — shared OUTPUT.** Track 1 must not later cite Track 3's propensity model as support for anything in this file. |

Additional note for Track 1's own register: Q6 consumed **no** project data file. It did not open
`guide_lfc.csv`, `interface_residues.csv`, `residue_annotation.csv` or any guide table. Its only inputs
were the open literature and the Protein Data Bank and UniProt web interfaces. So Q6 shares no input with
any other queen, which is the one clean thing about it.

---

## Entry B — for Track 3's input register (paste this row)

| input | what it is | who else uses it | shared? |
|---|---|---|---|
| `aiscientist/track1-firstprinciples/Q6-deaminase_preference.csv` (+ `Q6-SPEC-editing-propensity-input.md`) | the deaminase's 5′-nucleotide preference as an **ordinal class with a declared weight**, curated from primary records by Track 1 Queen Q6; **no sourced magnitudes exist** | Track 1 is the author; Track 2 does not use it | **DECLARED DEPENDENCY, NOT INDEPENDENT.** Track 3's `motif_5prime_nt` / `motif_class` columns in `scorability.csv` come from here. Any Track 1 / Track 3 agreement on rows whose Track 3 evidence is this motif is **one witness, not two** (D-034). Track 3 must say so wherever it reports such an agreement. |

---

## What Track 3 is explicitly relieved of, and what it is not

**Relieved of:** deriving the chemistry. The question "which 5′ base does the deaminase prefer" is
answered as far as the primary literature allows: `TC ≥ CC ≥ AC > GC` for rAPOBEC1 tethered in a base
editor (claim `P01`, Komor 2016, read FULL), with only the 5′-G case clearly depressed (`P02`) and no
dependence on bases further than one nucleotide away (`P05`). Track 3 should not re-read the BE3 and BE4
papers for this; Q6 read both in FULL and the result is in the table, including the magnitudes' absence.

**Not relieved of:** three things Q6 cannot supply.
1. **The guide-table join.** Deriving `nt_minus1` for each annotated edit from the coding sequence, and
   resolving which strand the deaminase acted on, is Track 3's work. The spec's failure mode F5 forces
   Track 3 to declare it did this. The four non-canonical accessions (D-300: BRCA1 P38398-7,
   HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396) are where a silent frame error would hide.
2. **The window-position term**, which `P11` says matters *more* than the motif. Q6 did not touch it.
3. **Any validation.** `P10` caps what the motif can explain at 15–32% of editing-efficiency variance on
   held-out sequences — and our box contains **no editing-efficiency readout at all**, so inside this box
   the prior is unfalsifiable except through the lethality label, which is the leakage channel. The spec's
   §4 kill criterion and §0 rule exist for this reason.

## Two findings Track 3 should take even if it drops the motif

Both came out of the same primary reading and are more decision-relevant than the 5′ base:

- **`P07`:** tethering a deaminase to Cas9 has been **measured** to abolish its intrinsic motif preference
  (A3A-BE3 showed no preference for cognate TCG over bystander GCT until re-engineered). The free enzyme's
  preference is an **upper bound** on the tethered editor's, never an estimate of it.
- **`P24`:** a near-zero log fold change has a **third** reading that D-045 does not list. BE3 product
  purity in HAP1 averaged **68 ± 6%** across 12 target cytosines in 6 loci — so about a third of *edited*
  reads were cytosine-to-guanine or cytosine-to-adenine, i.e. **a different amino-acid change from the one
  annotated**. Purity exceeded 98% in uracil-N-glycosylase-knockout HAP1, which identifies base-excision
  repair as the cause, and BE4 reduces non-thymine products 2.3 ± 0.3-fold versus BE3. Measure stated:
  6 loci in Komor's hands, not our 47 genes; product purity is site-dependent, so this is a magnitude for
  the scorability verdict, not a per-row correction. Our panel contains `be3` in HAP1, the exact
  combination measured.
