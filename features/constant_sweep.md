# Sweeping every constant I chose

**Perturbing an input is the only check for a structural artefact that needs no second reader** —
and the only one that would have caught the shared-keying failure in D-309, which two readers could
not, because ffff-cases and I made the same mistake and our agreement looked like corroboration. A
sweep over the pair-construction rule moves that estimate roughly sixfold; we would have seen it at
once. Rule adopted from their D-211: **sweep every constant either stream chose.**

A constant that changes a conclusion when nudged is not a parameter. It is an assumption, and it
has to be reported as one.

## 1. The fatal-replicate-pair gate — the one now doing the most work, never previously varied

It decides which genes can support task 1 at all, and it is what excluded CUL3 and POLR1C.

| gate | genes passing | CUL3 in? | POLR1C in? |
|---|---|---|---|
| >= 1 | 37 | yes | yes |
| >= 2 | 27 | no | no |
| >= 3 | 21 | no | no |
| >= 4 | 20 | no | no |
| >= 5 | 16 | no | no |
| >= 6 | 12 | no | no |
| >= 7 | 11 | no | no |
| >= 8 | 7 | no | no |
| >= 9 | 6 | no | no |
| >= 10 | 5 | no | no |
| >= 11 | 4 | no | no |
| >= 12 | 4 | no | no |
| >= 13 | 4 | no | no |
| >= 14 | 2 | no | no |
| >= 15 | 2 | no | no |

CUL3 enters at a gate of **1**, POLR1C at **1**.

## 2. The buried/exposed threshold (RSA), chosen at 0.25

Destabilisation probes against the interface probe's **1.15x**.

| RSA cut | volume >=60 A^3 | z | buried polar | z |
|---|---|---|---|---|
| 0.05 | **2.233x** | 7.28 | **2.228x** | 5.93 |
| 0.1 | **1.922x** | 6.69 | **1.831x** | 4.78 |
| 0.15 | **1.936x** | 7.49 | **1.861x** | 5.41 |
| 0.2 | **1.951x** | 8.31 | **2.085x** | 6.99 |
| 0.25 | **2.151x** | 10.14 | **2.286x** | 8.2 |
| 0.3 | **2.128x** | 10.44 | **2.57x** | 10.09 |
| 0.35 | **2.043x** | 10.2 | **2.37x** | 9.52 |
| 0.4 | **1.815x** | 8.67 | **2.218x** | 8.84 |
| 0.5 | **1.624x** | 7.27 | **2.097x** | 8.29 |

## 3. The pLDDT usability threshold, chosen at 70

| pLDDT cut | volume >=60 A^3 | z | usable rows |
|---|---|---|---|
| 0 | **1.923x** | 8.77 | 11989 |
| 30 | **1.923x** | 8.77 | 10950 |
| 50 | **1.98x** | 9.12 | 7402 |
| 60 | **2.02x** | 9.37 | 6941 |
| 70 | **2.151x** | 10.14 | 6443 |
| 80 | **2.228x** | 10.23 | 5783 |
| 90 | **2.207x** | 8.67 | 3906 |

## 4. The scorability gates, chosen at 5 fatal / 20 total

These decide which pairs the headline bar is averaged over.

| gates | pairs | mean physics MCC (missense) | median |
|---|---|---|---|
| fatal>=2,total>=10 | 206 | **0.0574** | 0.0166 |
| fatal>=3,total>=15 | 162 | **0.0686** | 0.0471 |
| fatal>=5,total>=20 | 123 | **0.0906** | 0.0686 |
| fatal>=8,total>=30 | 90 | **0.0951** | 0.0813 |
| fatal>=10,total>=40 | 82 | **0.0967** | 0.0813 |
| fatal>=15,total>=60 | 53 | **0.0748** | 0.0586 |

