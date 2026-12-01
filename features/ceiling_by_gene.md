# Per-gene label reliability and per-gene ceilings

The pooled numbers in D-307 (reliability 0.636, task-1 ceiling MCC 0.441, baseline at 20.6% of
achievable) are true but average over a per-gene range wide enough to invert the conclusion.
**On a gene whose labels have no reliability there is no achievable to take a percentage of.**
ffff-cases raised this; this is my own per-gene computation.

Strict pairing: two distinct guide ids within one editor, cell line, screen and library. Reliability floor for scoring: 0.2. Genes with fewer than 25 replicate pairs are not rated.

## Per gene

| gene | replicate pairs | reliability | continuous ceiling | **binary ceiling MCC** | mean abs diff |
|---|---|---|---|---|---|
| POLR1C | 42 | 0.8721 | 0.9339 | **1.0** | 0.2399 |
| BCL2L2 | 42 | 0.8394 | 0.9162 | **-** | 0.1825 |
| NFE2L2 | 84 | 0.8228 | 0.9071 | **0.3974** | 0.2852 |
| TFRC | 55 | 0.8144 | 0.9024 | **0.5794** | 0.4526 |
| CUL3 | 30 | 0.8117 | 0.9009 | **1.0** | 0.2821 |
| MCL1 | 90 | 0.7741 | 0.8798 | **1.0** | 0.2371 |
| BCL2L1 | 42 | 0.7682 | 0.8765 | **0.5** | 0.247 |
| ARNT | 138 | 0.7563 | 0.8696 | **0.808** | 0.2874 |
| KPNB1 | 84 | 0.7266 | 0.8524 | **0.6142** | 0.4148 |
| SOX10 | 120 | 0.7162 | 0.8463 | **0.9089** | 0.2775 |
| CD33 | 78 | 0.7038 | 0.8389 | **0.4398** | 0.2796 |
| HNRNPU | 77 | 0.7033 | 0.8386 | **0.3726** | 0.3956 |
| NF2 | 60 | 0.6769 | 0.8228 | **0.1336** | 0.4003 |
| PIK3CA | 90 | 0.6649 | 0.8154 | **0.5431** | 0.3498 |
| MED12 | 312 | 0.6512 | 0.8069 | **0.3561** | 0.31 |
| PEX6 | 288 | 0.6071 | 0.7792 | **0.5327** | 0.2757 |
| RNH1 | 72 | 0.605 | 0.7778 | **-** | 0.3249 |
| PAX8 | 96 | 0.557 | 0.7463 | **-** | 0.284 |
| ERBB2 | 348 | 0.5427 | 0.7366 | **0.2976** | 0.3143 |
| FBXO42 | 132 | 0.537 | 0.7328 | **0.3816** | 0.3266 |
| BRCA1 | 162 | 0.5156 | 0.718 | **0.2611** | 0.4645 |
| BRCA2 | 138 | 0.507 | 0.712 | **0.1099** | 0.4608 |
| EEF2 | 180 | 0.4732 | 0.6879 | **0.3338** | 0.5802 |
| BAX | 54 | 0.463 | 0.6805 | **-** | 0.3271 |
| SLC25A28 | 77 | 0.4471 | 0.6687 | **0.0766** | 0.3281 |
| PELP1 | 342 | 0.4395 | 0.663 | **0.3322** | 0.3276 |
| FOXA2 | 132 | 0.4078 | 0.6386 | **-** | 0.3099 |
| NF1 | 156 | 0.4077 | 0.6385 | **0.2351** | 0.4497 |
| SF3B1 | 102 | 0.3824 | 0.6183 | **0.2251** | 0.4895 |
| ICAM1 | 163 | 0.3545 | 0.5954 | **0.0697** | 0.3578 |
| YAP1 | 150 | 0.2646 | 0.5144 | **-** | 0.3392 |
| PEX10 | 54 | 0.1984 | 0.4455 | **-** | 0.3242 |
| STEAP3 | 96 | 0.1823 | 0.427 | **-** | 0.3308 |
| CD81 | 30 | 0.1703 | 0.4126 | **-** | 0.3315 |
| TNFSF10 | 30 | 0.072 | 0.2683 | **-** | 0.3843 |
| BAK1 | 12 | *too few pairs* | - | - | - |
| ELOF1 | 18 | *too few pairs* | - | - | - |
| FAS | 24 | *too few pairs* | - | - | - |
| HPRT1 | 6 | *too few pairs* | - | - | - |
| HRAS | 18 | *too few pairs* | - | - | - |
| NRAS | 6 | *too few pairs* | - | - | - |
| NUDT5 | 24 | *too few pairs* | - | - | - |
| PMAIP1 | 6 | *too few pairs* | - | - | - |
| PSMA6 | 6 | *too few pairs* | - | - | - |

## The consequence for scoring

- Genes rated: **35**
- At or above the 0.2 reliability floor: **31**
- **Below the floor, and therefore unscorable at all: 4** — CD81, PEX10, STEAP3, TNFSF10


### Per-pair ceilings are NOT estimable, and that is this script's main negative finding

A gene x cell-line pair has at most about 57 replicate pairs and often fewer than 10 fatal calls,
so its binary ceiling carries enormous error. Several come out near zero by chance, which makes
`baseline / ceiling` exceed 1 - an impossible value, since nothing can beat the ceiling. Raising
the fatal-call minimum to 5 did not fix it (BRCA1 / be4 / A375 still gives 6.12). **So no per-pair
fraction-of-ceiling is reported, and the figure must not be quoted from the JSON either.** The
pooled ceiling remains the only stable one.

### What the pooled ceiling is, and the one correction it needs

- Pooled reliability **0.6389**, pooled binary ceiling MCC **0.431**.
- Within gene x cell line, reliability falls to **0.553**, and between-gene variance accounts for **23.4%** of the total.
- Two guides in an essential gene both show depletion; two in a non-essential gene both show
  nothing. That agreement is real but it is agreement about **which gene they are in** - gene
  essentiality, the quantity D-304 showed leaks into scores. The baseline is scored *within* a
  gene and never gets to use it.
- So the ceiling relevant to a per-protein task is somewhat **below** the pooled 0.431. Per-group
  medians suggest roughly 0.37, but 22 of 39 groups are unusable, so that is indicative only.
- **The upshot: the physics baseline at 0.091 reaches roughly 21-25% of achievable, so D-307's
  20.6% stands approximately and the ~5x headroom conclusion survives.** The inflation is real
  but modest and does not change the decision.

**D-303's scorable criterion was too weak.** It required at least 5 fatal changes and at least
20 changes, which are both counts. Neither notices that a gene's labels may carry no
reproducible information. A gene below the reliability floor must be excluded from scoring, not
scored and recorded as a failure: any score against an unreliable label, high or low, is reading
noise. Reliability belongs in the criterion alongside the counts.

## Per scorable gene x cell line: baseline against its OWN ceiling

| gene / editor / line | baseline physics MCC | gene reliability | pair binary ceiling | ceiling estimate | below floor |
|---|---|---|---|---|---|
| BCL2L1|be3|OVCAR8 | 0.72 | 0.7682 | - | unstable - not reportable |  |
| BCL2L1|be3|HAP1 | 0.7009 | 0.7682 | - | unstable - not reportable |  |
| YAP1|be3|HA1E | 0.5864 | 0.2646 | - | unstable - not reportable |  |
| PEX6|be3|MELJUSO | 0.5025 | 0.6071 | 0.8842 | usable |  |
| MED12|be3|HAP1 | 0.4968 | 0.6512 | 0.4347 | usable |  |
| SLC25A28|be3|HAP1 | 0.4892 | 0.4471 | - | unstable - not reportable |  |
| YAP1|be3|OVCAR8 | 0.4518 | 0.2646 | - | unstable - not reportable |  |
| MED12|be3|HA1E | 0.394 | 0.6512 | 0.2614 | usable |  |
| TFRC|be3|MELJUSO | 0.3783 | 0.8144 | - | unstable - not reportable |  |
| PELP1|be3|MELJUSO | 0.3739 | 0.4395 | - | unstable - not reportable |  |
| CUL3|be3|OVCAR8 | 0.3432 | 0.8117 | - | unstable - not reportable |  |
| PEX10|be3|MELJUSO | 0.3348 | 0.1984 | - | unstable - not reportable | **YES** |
| HNRNPU|be3|HAP1 | 0.306 | 0.7033 | - | unstable - not reportable |  |
| SOX10|be3|A375 | 0.2873 | 0.7162 | - | unstable - not reportable |  |
| CUL3|be3|HA1E | 0.287 | 0.8117 | - | unstable - not reportable |  |
| TFRC|be3|HAP1 | 0.2853 | 0.8144 | - | unstable - not reportable |  |
| KPNB1|be3|HA1E | 0.2749 | 0.7266 | - | unstable - not reportable |  |
| KPNB1|be3|MELJUSO | 0.2739 | 0.7266 | - | unstable - not reportable |  |
| CUL3|be4|A375 | 0.2723 | 0.8117 | - | unstable - not reportable |  |
| CUL3|be3|MELJUSO | 0.2695 | 0.8117 | - | unstable - not reportable |  |
| SF3B1|be3|HAP1 | 0.2674 | 0.3824 | - | unstable - not reportable |  |
| CUL3|be3|HAP1 | 0.2611 | 0.8117 | - | unstable - not reportable |  |
| HNRNPU|be3|MELJUSO | 0.2526 | 0.7033 | - | unstable - not reportable |  |
| TFRC|be3|OVCAR8 | 0.25 | 0.8144 | - | unstable - not reportable |  |
| POLR1C|be3|HA1E | 0.2421 | 0.8721 | - | unstable - not reportable |  |
| POLR1C|be3|MELJUSO | 0.2421 | 0.8721 | - | unstable - not reportable |  |
| KPNB1|be3|OVCAR8 | 0.2407 | 0.7266 | - | unstable - not reportable |  |
| EEF2|be3|HA1E | 0.2348 | 0.4732 | - | unstable - not reportable |  |
| BRCA1|be3|OVCAR8 | 0.2192 | 0.5156 | 0.3162 | unstable - not reportable |  |
| PELP1|be3|HA1E | 0.2192 | 0.4395 | 0.3896 | usable |  |
| BRCA1|be4|A375 | 0.2186 | 0.5156 | 0.0357 | unstable - not reportable |  |
| BRCA1|be3|HAP1 | 0.2132 | 0.5156 | 0.4183 | unstable - not reportable |  |
| HPRT1|be3|OVCAR8 | 0.2125 | None | - | unstable - not reportable |  |
| EEF2|be3|OVCAR8 | 0.2091 | 0.4732 | 0.4987 | unstable - not reportable |  |
| EEF2|be3|MELJUSO | 0.2069 | 0.4732 | 0.2638 | unstable - not reportable |  |
| BRCA1|be3|MELJUSO | 0.2037 | 0.5156 | 0.1435 | unstable - not reportable |  |
| PELP1|be3|HAP1 | 0.1963 | 0.4395 | 0.4312 | usable |  |
| POLR1C|be3|HAP1 | 0.1933 | 0.8721 | - | unstable - not reportable |  |
| SF3B1|be3|MELJUSO | 0.1913 | 0.3824 | - | unstable - not reportable |  |
| ARNT|be3|A375 | 0.1886 | 0.7563 | - | unstable - not reportable |  |
| BRCA1|be3|HA1E | 0.1879 | 0.5156 | 0.4969 | unstable - not reportable |  |
| BRCA2|be3|HAP1 | 0.187 | 0.507 | - | unstable - not reportable |  |
| RNH1|be3|HA1E | 0.1852 | 0.605 | - | unstable - not reportable |  |
| MED12|be3|MELJUSO | 0.1787 | 0.6512 | 0.5029 | usable |  |
| PEX6|be4|A375 | 0.1774 | 0.6071 | - | unstable - not reportable |  |
| PEX6|be3|HA1E | 0.1771 | 0.6071 | - | unstable - not reportable |  |
| NFE2L2|be3|HA1E | 0.1741 | 0.8228 | - | unstable - not reportable |  |
| HNRNPU|be3|HA1E | 0.1665 | 0.7033 | - | unstable - not reportable |  |
| PELP1|be3|OVCAR8 | 0.1652 | 0.4395 | - | unstable - not reportable |  |
| SF3B1|be3|OVCAR8 | 0.1643 | 0.3824 | - | unstable - not reportable |  |
| BRCA2|be3|MELJUSO | 0.1506 | 0.507 | - | unstable - not reportable |  |
| NFE2L2|be3|HAP1 | 0.15 | 0.8228 | - | unstable - not reportable |  |
| EEF2|be3|HAP1 | 0.148 | 0.4732 | 0.3731 | unstable - not reportable |  |
| SF3B1|be3|A375 | 0.1477 | 0.3824 | - | unstable - not reportable |  |
| HPRT1|be3|MELJUSO | 0.1429 | None | - | unstable - not reportable |  |
| STEAP3|be3|HAP1 | 0.1385 | 0.1823 | - | unstable - not reportable | **YES** |
| KPNB1|be3|HAP1 | 0.1379 | 0.7266 | - | unstable - not reportable |  |
| PEX6|be3|HAP1 | 0.1379 | 0.6071 | - | unstable - not reportable |  |
| PEX6|be3|OVCAR8 | 0.1379 | 0.6071 | - | unstable - not reportable |  |
| SF3B1|be4|A375 | 0.1377 | 0.3824 | - | unstable - not reportable |  |
| SLC25A28|be3|HA1E | 0.1376 | 0.4471 | - | unstable - not reportable |  |
| BRCA2|be3|OVCAR8 | 0.1355 | 0.507 | - | unstable - not reportable |  |
| HNRNPU|be3|A375 | 0.1335 | 0.7033 | - | unstable - not reportable |  |
| PELP1|be4|A375 | 0.1171 | 0.4395 | - | unstable - not reportable |  |
| NFE2L2|be3|OVCAR8 | 0.1139 | 0.8228 | - | unstable - not reportable |  |
| NFE2L2|be4|A375 | 0.1139 | 0.8228 | - | unstable - not reportable |  |
| BRCA1|be3|A375 | 0.1125 | 0.5156 | 0.2039 | unstable - not reportable |  |
| POLR1C|be3|OVCAR8 | 0.1111 | 0.8721 | - | unstable - not reportable |  |
| CUL3|be3|A375 | 0.1087 | 0.8117 | - | unstable - not reportable |  |
| PEX6|be3|A375 | 0.1082 | 0.6071 | - | unstable - not reportable |  |
| ARNT|be4|A375 | 0.0969 | 0.7563 | - | unstable - not reportable |  |
| NFE2L2|be3|MELJUSO | 0.0893 | 0.8228 | - | unstable - not reportable |  |
| TFRC|be3|A375 | 0.0882 | 0.8144 | - | unstable - not reportable |  |
| TFRC|be3|HA1E | 0.0867 | 0.8144 | - | unstable - not reportable |  |
| TFRC|be4|A375 | 0.0867 | 0.8144 | - | unstable - not reportable |  |
| SF3B1|be3|HA1E | 0.0866 | 0.3824 | - | unstable - not reportable |  |
| BRCA2|be3|HA1E | 0.0831 | 0.507 | - | unstable - not reportable |  |
| PELP1|be3|A375 | 0.0765 | 0.4395 | - | unstable - not reportable |  |
| NFE2L2|be3|A375 | 0.0709 | 0.8228 | - | unstable - not reportable |  |
| BCL2L1|be3|MELJUSO | 0.0667 | 0.7682 | - | unstable - not reportable |  |
| HPRT1|be3|A375 | 0.0667 | None | - | unstable - not reportable |  |
| HPRT1|be3|HA1E | 0.0667 | None | - | unstable - not reportable |  |
| HPRT1|be3|HAP1 | 0.0667 | None | - | unstable - not reportable |  |
| NF1|be3|MELJUSO | 0.0583 | 0.4077 | - | unstable - not reportable |  |
| PIK3CA|be3|OVCAR8 | 0.0505 | 0.6649 | - | unstable - not reportable |  |
| RNH1|be3|HAP1 | 0.0491 | 0.605 | - | unstable - not reportable |  |
| HPRT1|be4|A375 | 0.0476 | None | - | unstable - not reportable |  |
| NF1|be3|A375 | 0.0465 | 0.4077 | - | unstable - not reportable |  |
| NF1|be3|HAP1 | 0.0465 | 0.4077 | - | unstable - not reportable |  |
| NF1|be3|HA1E | 0.0419 | 0.4077 | - | unstable - not reportable |  |
| MED12|be3|OVCAR8 | 0.0405 | 0.6512 | 0.1149 | unstable - not reportable |  |
| MED12|be3|A375 | 0.0379 | 0.6512 | - | unstable - not reportable |  |
| ARNT|be3|HAP1 | 0.037 | 0.7563 | - | unstable - not reportable |  |
| HNRNPU|be3|OVCAR8 | 0.0356 | 0.7033 | - | unstable - not reportable |  |
| FBXO42|be3|OVCAR8 | 0.0315 | 0.537 | - | unstable - not reportable |  |
| NF2|be3|MELJUSO | 0.0296 | 0.6769 | - | unstable - not reportable |  |
| NF1|be4|A375 | 0.028 | 0.4077 | - | unstable - not reportable |  |
| BRCA2|be3|A375 | 0.0231 | 0.507 | - | unstable - not reportable |  |
| PIK3CA|be3|HA1E | 0.0214 | 0.6649 | - | unstable - not reportable |  |
| PIK3CA|be3|MELJUSO | 0.0214 | 0.6649 | - | unstable - not reportable |  |
| FBXO42|be3|MELJUSO | 0.0011 | 0.537 | - | unstable - not reportable |  |
| FAS|be3|OVCAR8 | 0.0 | None | - | unstable - not reportable |  |
| PIK3CA|be3|A375 | -0.0071 | 0.6649 | - | unstable - not reportable |  |
| NF1|be3|OVCAR8 | -0.0131 | 0.4077 | - | unstable - not reportable |  |
| BRCA2|be4|A375 | -0.0134 | 0.507 | - | unstable - not reportable |  |
| FBXO42|be3|HA1E | -0.0163 | 0.537 | - | unstable - not reportable |  |
| TNFSF10|be3|A375 | -0.0222 | 0.072 | - | unstable - not reportable | **YES** |
| TNFSF10|be3|HAP1 | -0.0222 | 0.072 | - | unstable - not reportable | **YES** |
| ERBB2|be3|A375 | -0.0276 | 0.5427 | 0.4013 | usable |  |
| ERBB2|be3|HAP1 | -0.0276 | 0.5427 | - | unstable - not reportable |  |
| ERBB2|be3|OVCAR8 | -0.0276 | 0.5427 | - | unstable - not reportable |  |
| PIK3CA|be4|A375 | -0.0354 | 0.6649 | - | unstable - not reportable |  |
| PIK3CA|be3|HAP1 | -0.0472 | 0.6649 | - | unstable - not reportable |  |
| ARNT|be3|HA1E | -0.0541 | 0.7563 | - | unstable - not reportable |  |
| EEF2|be3|A375 | -0.0565 | 0.4732 | - | unstable - not reportable |  |
| ERBB2|be3|HA1E | -0.0569 | 0.5427 | - | unstable - not reportable |  |
| KPNB1|be3|A375 | -0.0607 | 0.7266 | - | unstable - not reportable |  |
| PAX8|be3|HA1E | -0.0625 | 0.557 | - | unstable - not reportable |  |
| ARNT|be3|MELJUSO | -0.0636 | 0.7563 | - | unstable - not reportable |  |
| ARNT|be3|OVCAR8 | -0.0636 | 0.7563 | - | unstable - not reportable |  |
| FBXO42|be4|A375 | -0.0661 | 0.537 | - | unstable - not reportable |  |
| MED12|be4|A375 | -0.0729 | 0.6512 | - | unstable - not reportable |  |
| POLR1C|be3|A375 | -0.094 | 0.8721 | - | unstable - not reportable |  |
| CD33|be4|A375 | -0.0943 | 0.7038 | - | unstable - not reportable |  |
| SLC25A28|be3|A375 | -0.1 | 0.4471 | - | unstable - not reportable |  |
| SLC25A28|be3|OVCAR8 | -0.1 | 0.4471 | - | unstable - not reportable |  |
| FBXO42|be3|A375 | -0.1026 | 0.537 | - | unstable - not reportable |  |
| FBXO42|be3|HAP1 | -0.1026 | 0.537 | - | unstable - not reportable |  |
| NF2|be3|HAP1 | -0.1111 | 0.6769 | - | unstable - not reportable |  |
| NF2|be3|OVCAR8 | -0.1111 | 0.6769 | - | unstable - not reportable |  |
| NF2|be3|HA1E | -0.1321 | 0.6769 | - | unstable - not reportable |  |
| KPNB1|be4|A375 | -0.1423 | 0.7266 | - | unstable - not reportable |  |
| POLR1C|be4|A375 | -0.1429 | 0.8721 | - | unstable - not reportable |  |
| HNRNPU|be4|A375 | -0.1481 | 0.7033 | - | unstable - not reportable |  |
| BAX|be3|HA1E | -0.1786 | 0.463 | - | unstable - not reportable |  |

