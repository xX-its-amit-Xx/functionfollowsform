# Does the destabilisation result depend on the unverified scales?

D-306 is this stream's main surviving positive finding, and it rests on absolute thresholds —
buried plus a side-chain volume increase of at least 40 or 60 cubic angstrom — taken from a scale
(Zamyatnin 1972) that I entered from memory and marked **unverified** in `SOURCES.md`.

Checking the digits against the paper tells you whether *these numbers* are right. The stronger
question is whether the **finding** depends on them at all. If it survives perturbing every value,
replacing the scale with a quantity that needs no citation, and discarding magnitudes entirely,
then a transcription error cannot be what produced it.

Throughout: **2181 fatal** and **11878 non-fatal** missense changes, scorable
pairs only. The interface probe is shown for comparison because the *ordering* between them is
what D-306 actually claims.

## 0. As published

| probe | fatal | non-fatal | enrichment | z |
|---|---|---|---|---|
| `ge_40_A3` | 340 | 1116 | **1.66x** | +8.73 |
| `ge_60_A3` | 220 | 557 | **2.15x** | +10.14 |

## 1. Every residue volume jittered by ±10%, independently, 200 trials

Simulates transcription errors in the table.

| probe | trials | median enrichment | min | max |
|---|---|---|---|---|
| `ge_40_A3` | 200 | **1.659x** | 1.304x | 2.139x |
| `ge_60_A3` | 200 | **1.986x** | 1.433x | 2.244x |

## 2. Heavy-atom count instead of volume — no table, no citation

The number of non-hydrogen atoms in each side chain, counted from the chemical structure.
Glycine's side chain is one hydrogen, so zero; alanine's is a methyl group, so one; tryptophan's
indole is nine carbons and a nitrogen, so ten. This cannot be mis-transcribed because it is
arithmetic on structures that are not in dispute.

| probe | fatal | non-fatal | enrichment | z |
|---|---|---|---|---|
| `gain_ge_2_heavy_atoms` | 386 | 1223 | **1.72x** | +9.98 |
| `gain_ge_3_heavy_atoms` | 285 | 854 | **1.82x** | +9.25 |
| `gain_ge_4_heavy_atoms` | 205 | 514 | **2.17x** | +9.88 |

## 3. Rank only — magnitudes discarded entirely

Keeps only *how far up the size order* the substitution moves. The notion of "40 cubic
angstrom" disappears.

| probe | fatal | non-fatal | enrichment | z |
|---|---|---|---|---|
| `up_ge_1_rank_steps` | 685 | 2545 | **1.47x** | +10.19 |
| `up_ge_5_rank_steps` | 408 | 1226 | **1.81x** | +11.23 |
| `up_ge_8_rank_steps` | 221 | 657 | **1.83x** | +8.16 |
| `up_ge_10_rank_steps` | 214 | 533 | **2.19x** | +10.19 |

## 4. Threshold sweep

| cut-off (cubic angstrom) | fatal | non-fatal | enrichment | z |
|---|---|---|---|---|
| `10` | 595 | 2295 | **1.41x** | +8.45 |
| `20` | 595 | 2295 | **1.41x** | +8.45 |
| `30` | 414 | 1284 | **1.76x** | +10.77 |
| `40` | 340 | 1116 | **1.66x** | +8.73 |
| `50` | 289 | 1011 | **1.56x** | +7.02 |
| `60` | 220 | 557 | **2.15x** | +10.14 |
| `80` | 140 | 359 | **2.12x** | +7.88 |
| `100` | 99 | 264 | **2.04x** | +6.27 |
| `120` | 0 | 0 | **-** | - |

## Verdict

- Interface probe, for comparison: **1.15x**
- Destabilisation probes tested across all formulations: **9**
- Of those, exceeding the interface probe: **9**

**the ordering destabilisation > interface holds under every formulation tested, including ones that use no published scale at all**

So the scales still ought to be verified — an absolute figure quoted in a specification must be
right — but **D-306's conclusion does not rest on them.** The claim that destabilisation
dominates over lost interfaces reproduces when the volume scale is replaced by a count of heavy
atoms that needs no citation, and when magnitudes are thrown away in favour of rank order.

