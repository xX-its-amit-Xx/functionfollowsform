# The baseline that has to be beaten

Physical and annotation rules, no literature, no fitted model, nothing learned from the labels.
If an agent cannot beat this, it is not reasoning (D-014 point 2).

## How it is scored

**Matthews correlation coefficient (MCC)**, not accuracy. Fatal changes are a minority, so an
agent answering "nothing is fatal" scores high accuracy while discovering nothing. MCC uses all
four cells of the confusion matrix and sits near zero for any constant answer.

**Per protein and per cell line.** Essentiality is a property of the cell, not the protein (D-016).

**Threshold from the non-targeting controls, per cell line** (the 5th percentile, a 5% empirical false-positive rate by construction):

| editor / cell line | threshold LFC | control guides | control mean | control SD |
|---|---|---|---|---|
| be3 / A375 | -0.88244 | 31537 | -0.00632 | 0.43384 |
| be3 / HA1E | -0.63979 | 31537 | 0.02116 | 0.34031 |
| be3 / HAP1 | -0.8359 | 31537 | 0.03547 | 0.43598 |
| be3 / MELJUSO | -0.83232 | 31537 | 0.02496 | 0.4122 |
| be3 / OVCAR8 | -0.89146 | 31537 | 0.02815 | 0.43985 |
| be4 / A375 | -0.93165 | 31443 | -0.0251 | 0.45188 |

**Same budget for every predictor**: each score is cut so that the number of changes it calls
fatal equals the number actually fatal, so nothing wins by being more trigger-happy.

**Power before score.** For a gene that is not essential in a line, no change of any kind can
deplete cells, so there is no signal for any method to find and an MCC near zero says nothing
about the method. A gene x cell-line pair is scored only with at least 5 fatal
changes and 20 changes total. The diluted all-pairs number is shown too.

## Headline

| predictor | mean MCC (scorable pairs) | pairs | median | min | max | mean MCC (all pairs, diluted) |
|---|---|---|---|---|---|---|
| `physics_only` | **0.1198** | 135 | 0.1111 | -0.1786 | 0.72 | 0.1039 |
| `annotation_only` | **0.076** | 135 | 0.0357 | -0.3415 | 0.8504 | 0.0598 |
| `interface_only` | **0.0621** | 135 | 0.039 | -0.3415 | 0.8504 | 0.0576 |
| `physics_plus_annotation` | **0.1263** | 135 | 0.0922 | -0.1786 | 0.8504 | 0.1028 |
| `physics_plus_interface` | **0.1156** | 135 | 0.0765 | -0.1786 | 0.8504 | 0.0956 |
| `all_three` | **0.1111** | 135 | 0.0667 | -0.1786 | 0.8504 | 0.0966 |
| `stop_gain_only` | **0.0733** | 135 | 0.0465 | -0.3415 | 0.8504 | 0.0613 |

### The gaming floor

- **all-zeros** (call nothing fatal): MCC **undefined** - a constant predictor has no correlation - but accuracy **0.8007**. This is the number an agent can score while discovering nothing, and it is why accuracy is not used.
- **all-ones** (call everything fatal): MCC undefined, accuracy **0.1993**.

## Per cell line

| predictor | be3/A375 | be3/HA1E | be3/HAP1 | be3/MELJUSO | be3/OVCAR8 | be4/A375 |
|---|---|---|---|---|---|---|
| `physics_only` | 0.0466 (n=22) | 0.1261 (n=25) | 0.1679 (n=25) | 0.1859 (n=21) | 0.1382 (n=24) | 0.0323 (n=18) |
| `annotation_only` | 0.0033 (n=22) | 0.0935 (n=25) | 0.1146 (n=25) | 0.1529 (n=21) | 0.095 (n=24) | -0.0284 (n=18) |
| `interface_only` | -0.0123 (n=22) | 0.0806 (n=25) | 0.1186 (n=25) | 0.1106 (n=21) | 0.0734 (n=24) | -0.0228 (n=18) |
| `physics_plus_annotation` | 0.0448 (n=22) | 0.1453 (n=25) | 0.2017 (n=25) | 0.1992 (n=21) | 0.1297 (n=24) | 0.0056 (n=18) |
| `physics_plus_interface` | 0.0398 (n=22) | 0.1275 (n=25) | 0.1952 (n=25) | 0.1649 (n=21) | 0.1238 (n=24) | 0.0131 (n=18) |
| `all_three` | 0.0408 (n=22) | 0.1372 (n=25) | 0.1843 (n=25) | 0.1686 (n=21) | 0.108 (n=24) | -0.0037 (n=18) |
| `stop_gain_only` | -0.0043 (n=22) | 0.0829 (n=25) | 0.117 (n=25) | 0.146 (n=21) | 0.1059 (n=24) | -0.0338 (n=18) |

## Scorable gene x cell-line pairs

| gene | editor | line | changes | fatal | rate | physics | annotation | both | stop-gain only |
|---|---|---|---|---|---|---|---|---|---|
| BCL2L1 | be3 | HAP1 | 35 | 9 | 25.7% | +0.701 | +0.850 | +0.850 | +0.850 |
| RNH1 | be3 | HA1E | 71 | 10 | 14.1% | +0.185 | +0.767 | +0.767 | +0.767 |
| BCL2L1 | be3 | OVCAR8 | 35 | 10 | 28.6% | +0.720 | +0.720 | +0.720 | +0.720 |
| YAP1 | be3 | HA1E | 91 | 11 | 12.1% | +0.586 | +0.586 | +0.586 | +0.586 |
| BCL2L1 | be3 | MELJUSO | 35 | 5 | 14.3% | +0.067 | +0.533 | +0.533 | +0.300 |
| RNH1 | be3 | HAP1 | 71 | 7 | 9.9% | +0.049 | +0.525 | +0.525 | +0.525 |
| PEX6 | be3 | MELJUSO | 180 | 13 | 7.2% | +0.502 | +0.420 | +0.502 | +0.420 |
| MED12 | be3 | HAP1 | 310 | 44 | 14.2% | +0.497 | +0.417 | +0.497 | +0.417 |
| SLC25A28 | be3 | HAP1 | 55 | 17 | 30.9% | +0.489 | -0.277 | +0.489 | -0.277 |
| YAP1 | be3 | OVCAR8 | 91 | 8 | 8.8% | +0.452 | +0.452 | +0.452 | +0.452 |
| CUL3 | be3 | OVCAR8 | 50 | 21 | 42.0% | +0.343 | -0.067 | +0.425 | +0.343 |
| MED12 | be3 | HA1E | 310 | 49 | 15.8% | +0.394 | +0.297 | +0.394 | +0.321 |
| TFRC | be3 | MELJUSO | 54 | 16 | 29.6% | +0.378 | +0.201 | +0.378 | +0.201 |
| CUL3 | be3 | HA1E | 50 | 17 | 34.0% | +0.287 | -0.070 | +0.376 | +0.198 |
| HNRNPU | be3 | HA1E | 93 | 22 | 23.7% | +0.167 | +0.524 | +0.345 | +0.107 |
| CUL3 | be3 | HAP1 | 50 | 21 | 42.0% | +0.261 | +0.015 | +0.343 | +0.261 |
| PEX10 | be3 | MELJUSO | 51 | 5 | 9.8% | +0.335 | +0.335 | +0.335 | +0.335 |
| HNRNPU | be3 | HAP1 | 93 | 26 | 28.0% | +0.306 | +0.519 | +0.306 | +0.092 |
| HNRNPU | be3 | MELJUSO | 93 | 26 | 28.0% | +0.253 | +0.466 | +0.306 | +0.039 |
| EEF2 | be3 | HAP1 | 131 | 41 | 31.3% | +0.148 | +0.290 | +0.290 | +0.219 |
| SOX10 | be3 | A375 | 65 | 8 | 12.3% | +0.287 | +0.002 | +0.287 | +0.002 |
| EEF2 | be3 | HA1E | 131 | 24 | 18.3% | +0.235 | +0.286 | +0.286 | +0.184 |
| TFRC | be3 | HAP1 | 54 | 20 | 37.0% | +0.285 | +0.127 | +0.285 | +0.047 |
| KPNB1 | be3 | HA1E | 82 | 23 | 28.1% | +0.275 | +0.094 | +0.275 | +0.094 |
| KPNB1 | be3 | MELJUSO | 82 | 31 | 37.8% | +0.274 | +0.118 | +0.274 | +0.118 |
| CUL3 | be4 | A375 | 50 | 13 | 26.0% | +0.272 | +0.064 | +0.272 | +0.064 |
| PELP1 | be3 | MELJUSO | 240 | 10 | 4.2% | +0.374 | +0.061 | +0.270 | +0.061 |
| CUL3 | be3 | MELJUSO | 50 | 22 | 44.0% | +0.270 | +0.026 | +0.270 | +0.270 |
| BRCA1 | be3 | HA1E | 142 | 34 | 23.9% | +0.188 | +0.227 | +0.265 | +0.304 |
| EEF2 | be3 | MELJUSO | 131 | 27 | 20.6% | +0.207 | +0.254 | +0.254 | +0.207 |
| TFRC | be3 | OVCAR8 | 54 | 12 | 22.2% | +0.250 | +0.036 | +0.250 | +0.036 |
| HNRNPU | be3 | A375 | 93 | 23 | 24.7% | +0.134 | +0.422 | +0.249 | +0.018 |
| POLR1C | be3 | MELJUSO | 48 | 10 | 20.8% | +0.242 | +0.242 | +0.242 | +0.242 |
| BRCA1 | be3 | MELJUSO | 142 | 35 | 24.6% | +0.204 | +0.204 | +0.242 | +0.242 |
| KPNB1 | be3 | OVCAR8 | 82 | 28 | 34.2% | +0.241 | +0.132 | +0.241 | +0.132 |
| TNFSF10 | be3 | A375 | 23 | 5 | 21.7% | -0.022 | -0.022 | +0.233 | -0.278 |
| TNFSF10 | be3 | HAP1 | 23 | 5 | 21.7% | -0.022 | -0.022 | +0.233 | -0.278 |
| SF3B1 | be3 | HAP1 | 120 | 42 | 35.0% | +0.267 | -0.026 | +0.231 | +0.121 |
| PELP1 | be3 | HA1E | 240 | 18 | 7.5% | +0.219 | +0.039 | +0.219 | +0.039 |
| BRCA1 | be4 | A375 | 142 | 36 | 25.4% | +0.219 | +0.144 | +0.219 | +0.181 |
| HPRT1 | be3 | OVCAR8 | 21 | 5 | 23.8% | +0.212 | -0.050 | +0.212 | +0.212 |
| EEF2 | be3 | OVCAR8 | 131 | 25 | 19.1% | +0.209 | +0.259 | +0.209 | +0.209 |
| CUL3 | be3 | A375 | 50 | 17 | 34.0% | +0.109 | -0.159 | +0.198 | +0.109 |
| PELP1 | be3 | HAP1 | 240 | 25 | 10.4% | +0.196 | -0.027 | +0.196 | +0.062 |
| POLR1C | be3 | HAP1 | 48 | 14 | 29.2% | +0.193 | +0.193 | +0.193 | +0.092 |
| ARNT | be3 | A375 | 117 | 14 | 12.0% | +0.189 | +0.189 | +0.189 | +0.189 |
| BRCA1 | be3 | OVCAR8 | 142 | 45 | 31.7% | +0.219 | +0.187 | +0.187 | +0.252 |
| MED12 | be3 | MELJUSO | 310 | 39 | 12.6% | +0.179 | +0.179 | +0.179 | +0.179 |
| BRCA2 | be3 | HAP1 | 187 | 95 | 50.8% | +0.187 | +0.187 | +0.166 | +0.273 |
| PELP1 | be3 | OVCAR8 | 240 | 10 | 4.2% | +0.165 | -0.043 | +0.165 | -0.043 |
| BRCA1 | be3 | HAP1 | 142 | 48 | 33.8% | +0.213 | +0.150 | +0.150 | +0.245 |
| SF3B1 | be3 | A375 | 120 | 32 | 26.7% | +0.148 | +0.020 | +0.148 | +0.062 |
| ERBB2 | be3 | A375 | 223 | 6 | 2.7% | -0.028 | +0.144 | +0.144 | -0.028 |
| ERBB2 | be3 | HAP1 | 223 | 6 | 2.7% | -0.028 | +0.144 | +0.144 | -0.028 |
| ERBB2 | be3 | OVCAR8 | 223 | 6 | 2.7% | -0.028 | +0.144 | +0.144 | -0.028 |
| HPRT1 | be3 | MELJUSO | 21 | 7 | 33.3% | +0.143 | -0.071 | +0.143 | +0.143 |
| KPNB1 | be3 | HAP1 | 82 | 33 | 40.2% | +0.138 | +0.036 | +0.138 | +0.036 |
| PEX6 | be3 | HAP1 | 180 | 6 | 3.3% | +0.138 | +0.138 | +0.138 | +0.138 |
| SF3B1 | be4 | A375 | 119 | 23 | 19.3% | +0.138 | +0.138 | +0.138 | +0.138 |
| SLC25A28 | be3 | HA1E | 55 | 14 | 25.4% | +0.138 | -0.342 | +0.138 | -0.342 |
| SF3B1 | be3 | HA1E | 120 | 31 | 25.8% | +0.087 | -0.000 | +0.130 | +0.043 |
| POLR1C | be3 | HA1E | 48 | 10 | 20.8% | +0.242 | +0.242 | +0.116 | +0.242 |
| SF3B1 | be3 | MELJUSO | 120 | 38 | 31.7% | +0.191 | +0.037 | +0.114 | +0.191 |
| NFE2L2 | be3 | OVCAR8 | 51 | 14 | 27.5% | +0.114 | +0.114 | +0.114 | +0.212 |
| NFE2L2 | be4 | A375 | 51 | 14 | 27.5% | +0.114 | +0.114 | +0.114 | +0.212 |
| POLR1C | be3 | OVCAR8 | 48 | 12 | 25.0% | +0.111 | +0.111 | +0.111 | +0.111 |
| ARNT | be4 | A375 | 117 | 11 | 9.4% | +0.097 | +0.097 | +0.097 | +0.097 |
| BRCA2 | be3 | OVCAR8 | 187 | 84 | 44.9% | +0.136 | +0.136 | +0.092 | +0.157 |
| NFE2L2 | be3 | MELJUSO | 51 | 16 | 31.4% | +0.089 | +0.089 | +0.089 | +0.089 |
| TFRC | be3 | HA1E | 54 | 11 | 20.4% | +0.087 | -0.142 | +0.087 | -0.028 |
| TFRC | be4 | A375 | 54 | 11 | 20.4% | +0.087 | -0.142 | +0.087 | -0.142 |
| BRCA1 | be3 | A375 | 142 | 32 | 22.5% | +0.113 | +0.072 | +0.072 | +0.113 |
| NFE2L2 | be3 | HA1E | 51 | 13 | 25.5% | +0.174 | +0.174 | +0.071 | +0.174 |
| HPRT1 | be3 | A375 | 21 | 6 | 28.6% | +0.067 | -0.167 | +0.067 | +0.067 |
| HPRT1 | be3 | HA1E | 21 | 6 | 28.6% | +0.067 | -0.167 | +0.067 | +0.067 |
| HPRT1 | be3 | HAP1 | 21 | 6 | 28.6% | +0.067 | -0.167 | +0.067 | +0.067 |
| BRCA2 | be3 | MELJUSO | 187 | 81 | 43.3% | +0.151 | +0.042 | +0.064 | +0.129 |
| NF1 | be3 | MELJUSO | 226 | 40 | 17.7% | +0.058 | +0.089 | +0.058 | +0.028 |
| NFE2L2 | be3 | HAP1 | 51 | 15 | 29.4% | +0.150 | +0.056 | +0.056 | +0.150 |
| SF3B1 | be3 | OVCAR8 | 120 | 39 | 32.5% | +0.164 | +0.012 | +0.050 | +0.126 |
| HPRT1 | be4 | A375 | 20 | 6 | 30.0% | +0.048 | -0.191 | +0.048 | -0.191 |
| NF1 | be3 | A375 | 226 | 41 | 18.1% | +0.046 | +0.076 | +0.046 | +0.046 |
| NF1 | be3 | HAP1 | 226 | 41 | 18.1% | +0.046 | -0.013 | +0.046 | +0.046 |
| ARNT | be3 | HAP1 | 117 | 9 | 7.7% | +0.037 | +0.037 | +0.037 | +0.037 |
| HNRNPU | be3 | OVCAR8 | 93 | 18 | 19.4% | +0.036 | +0.311 | +0.036 | -0.033 |
| FBXO42 | be3 | OVCAR8 | 129 | 18 | 14.0% | +0.032 | +0.096 | +0.032 | -0.033 |
| ERBB2 | be3 | HA1E | 223 | 12 | 5.4% | -0.057 | +0.031 | +0.031 | -0.057 |
| NF2 | be3 | MELJUSO | 60 | 7 | 11.7% | +0.030 | +0.030 | +0.030 | +0.030 |
| NF1 | be4 | A375 | 226 | 40 | 17.7% | +0.028 | +0.028 | +0.028 | -0.063 |
| BRCA2 | be3 | A375 | 187 | 67 | 35.8% | +0.023 | +0.046 | +0.023 | +0.139 |
| BRCA2 | be3 | HA1E | 187 | 74 | 39.6% | +0.083 | +0.038 | +0.016 | +0.105 |
| MED12 | be3 | OVCAR8 | 310 | 30 | 9.7% | +0.041 | +0.004 | +0.004 | +0.077 |
| FBXO42 | be3 | MELJUSO | 129 | 16 | 12.4% | +0.001 | +0.001 | +0.001 | +0.001 |
| FAS | be3 | OVCAR8 | 25 | 5 | 20.0% | +0.000 | +0.000 | +0.000 | +0.000 |
| PIK3CA | be3 | OVCAR8 | 94 | 22 | 23.4% | +0.051 | +0.051 | -0.009 | -0.068 |
| NF1 | be3 | OVCAR8 | 226 | 41 | 18.1% | -0.013 | -0.013 | -0.013 | +0.017 |
| TFRC | be3 | A375 | 54 | 13 | 24.1% | +0.088 | -0.216 | -0.013 | -0.114 |
| FBXO42 | be3 | HA1E | 129 | 17 | 13.2% | -0.016 | +0.051 | -0.016 | -0.084 |
| PEX6 | be4 | A375 | 182 | 5 | 2.8% | +0.177 | -0.028 | -0.028 | -0.028 |
| PEX6 | be3 | HA1E | 180 | 5 | 2.8% | +0.177 | -0.029 | -0.029 | -0.029 |
| NF1 | be3 | HA1E | 226 | 33 | 14.6% | +0.042 | -0.100 | -0.029 | -0.100 |
| PELP1 | be4 | A375 | 240 | 7 | 2.9% | +0.117 | -0.030 | -0.030 | -0.030 |
| NFE2L2 | be3 | A375 | 51 | 13 | 25.5% | +0.071 | +0.071 | -0.032 | +0.071 |
| PEX6 | be3 | OVCAR8 | 180 | 6 | 3.3% | +0.138 | -0.035 | -0.035 | -0.035 |
| PIK3CA | be3 | HA1E | 94 | 23 | 24.5% | +0.021 | +0.021 | -0.036 | -0.094 |
| PIK3CA | be3 | MELJUSO | 94 | 23 | 24.5% | +0.021 | +0.021 | -0.036 | -0.094 |
| PELP1 | be3 | A375 | 240 | 9 | 3.8% | +0.076 | -0.039 | -0.039 | -0.039 |
| PEX6 | be3 | A375 | 180 | 7 | 3.9% | +0.108 | -0.041 | -0.041 | -0.041 |
| PIK3CA | be3 | HAP1 | 94 | 29 | 30.9% | -0.047 | +0.003 | -0.047 | -0.097 |
| ARNT | be3 | HA1E | 117 | 6 | 5.1% | -0.054 | -0.054 | -0.054 | -0.054 |
| EEF2 | be3 | A375 | 131 | 7 | 5.3% | -0.057 | -0.057 | -0.057 | -0.057 |
| KPNB1 | be3 | A375 | 82 | 15 | 18.3% | -0.061 | +0.102 | -0.061 | -0.061 |
| PAX8 | be3 | HA1E | 85 | 5 | 5.9% | -0.062 | -0.062 | -0.062 | -0.062 |
| PIK3CA | be3 | A375 | 94 | 24 | 25.5% | -0.007 | -0.007 | -0.063 | -0.119 |
| ARNT | be3 | MELJUSO | 117 | 7 | 6.0% | -0.064 | -0.064 | -0.064 | -0.064 |
| ARNT | be3 | OVCAR8 | 117 | 7 | 6.0% | -0.064 | -0.064 | -0.064 | -0.064 |
| FBXO42 | be4 | A375 | 129 | 8 | 6.2% | -0.066 | -0.066 | -0.066 | -0.066 |
| MED12 | be3 | A375 | 310 | 20 | 6.5% | +0.038 | -0.069 | -0.069 | -0.015 |
| MED12 | be4 | A375 | 309 | 21 | 6.8% | -0.073 | -0.073 | -0.073 | -0.073 |
| STEAP3 | be3 | HAP1 | 70 | 5 | 7.1% | +0.139 | -0.077 | -0.077 | +0.139 |
| BRCA2 | be4 | A375 | 187 | 62 | 33.2% | -0.013 | -0.086 | -0.086 | -0.037 |
| PIK3CA | be4 | A375 | 94 | 25 | 26.6% | -0.035 | -0.035 | -0.090 | -0.144 |
| POLR1C | be3 | A375 | 48 | 9 | 18.8% | -0.094 | -0.094 | -0.094 | +0.043 |
| CD33 | be4 | A375 | 58 | 5 | 8.6% | -0.094 | -0.094 | -0.094 | -0.094 |
| SLC25A28 | be3 | A375 | 55 | 5 | 9.1% | -0.100 | -0.100 | -0.100 | -0.100 |
| SLC25A28 | be3 | OVCAR8 | 55 | 5 | 9.1% | -0.100 | -0.100 | -0.100 | -0.100 |
| FBXO42 | be3 | A375 | 129 | 12 | 9.3% | -0.103 | -0.103 | -0.103 | -0.103 |
| FBXO42 | be3 | HAP1 | 129 | 12 | 9.3% | -0.103 | -0.103 | -0.103 | -0.103 |
| NF2 | be3 | HAP1 | 60 | 6 | 10.0% | -0.111 | -0.111 | -0.111 | -0.111 |
| NF2 | be3 | OVCAR8 | 60 | 6 | 10.0% | -0.111 | -0.111 | -0.111 | -0.111 |
| NF2 | be3 | HA1E | 60 | 7 | 11.7% | -0.132 | -0.132 | -0.132 | -0.132 |
| KPNB1 | be4 | A375 | 82 | 15 | 18.3% | -0.142 | -0.061 | -0.142 | -0.142 |
| POLR1C | be4 | A375 | 48 | 6 | 12.5% | -0.143 | -0.143 | -0.143 | -0.143 |
| HNRNPU | be4 | A375 | 93 | 12 | 12.9% | -0.148 | -0.148 | -0.148 | -0.148 |
| BAX | be3 | HA1E | 33 | 5 | 15.2% | -0.179 | +0.057 | -0.179 | -0.179 |

## Feature enrichment among fatal changes

Measure: the fraction of changes carrying the feature among fatal versus non-fatal changes,
restricted to the genes scorable in that cell line. Enrichment is the ratio of those fractions.
A ratio near 1 means the feature does not separate the classes.

### be3/A375 - 385 fatal of 2641 changes, 22 genes

| feature | fatal with | fatal % | non-fatal with | non-fatal % | enrichment |
|---|---|---|---|---|---|
| `is_stop_gain` | 55/385 | 14.3% | 212/2256 | 9.4% | 1.52x |
| `charge_flip` | 46/385 | 11.9% | 222/2256 | 9.8% | 1.21x |
| `charge_lost` | 46/385 | 11.9% | 294/2256 | 13.0% | 0.92x |
| `buried_rsa_lt_0.25_confident` | 110/385 | 28.6% | 536/2256 | 23.8% | 1.20x |
| `volume_increase_ge_60A3` | 77/385 | 20.0% | 478/2256 | 21.2% | 0.94x |
| `proline_introduced` | 0/385 | 0.0% | 0/2256 | 0.0% | - |
| `in_annotated_domain` | 52/385 | 13.5% | 227/2256 | 10.1% | 1.34x |
| `has_mutagenesis_annotation` | 6/385 | 1.6% | 19/2256 | 0.8% | 1.85x |
| `to_hydrophobic_from_polar_or_charged` | 78/385 | 20.3% | 446/2256 | 19.8% | 1.02x |

### be3/HA1E - 480 fatal of 2893 changes, 25 genes

| feature | fatal with | fatal % | non-fatal with | non-fatal % | enrichment |
|---|---|---|---|---|---|
| `is_stop_gain` | 99/480 | 20.6% | 208/2413 | 8.6% | 2.39x |
| `charge_flip` | 56/480 | 11.7% | 244/2413 | 10.1% | 1.15x |
| `charge_lost` | 44/480 | 9.2% | 327/2413 | 13.6% | 0.68x |
| `buried_rsa_lt_0.25_confident` | 147/480 | 30.6% | 575/2413 | 23.8% | 1.28x |
| `volume_increase_ge_60A3` | 92/480 | 19.2% | 501/2413 | 20.8% | 0.92x |
| `proline_introduced` | 0/480 | 0.0% | 0/2413 | 0.0% | - |
| `in_annotated_domain` | 65/480 | 13.5% | 250/2413 | 10.4% | 1.31x |
| `has_mutagenesis_annotation` | 9/480 | 1.9% | 30/2413 | 1.2% | 1.51x |
| `to_hydrophobic_from_polar_or_charged` | 84/480 | 17.5% | 476/2413 | 19.7% | 0.89x |

### be3/HAP1 - 582 fatal of 2812 changes, 25 genes

| feature | fatal with | fatal % | non-fatal with | non-fatal % | enrichment |
|---|---|---|---|---|---|
| `is_stop_gain` | 134/582 | 23.0% | 166/2230 | 7.4% | 3.09x |
| `charge_flip` | 66/582 | 11.3% | 223/2230 | 10.0% | 1.13x |
| `charge_lost` | 53/582 | 9.1% | 308/2230 | 13.8% | 0.66x |
| `buried_rsa_lt_0.25_confident` | 182/582 | 31.3% | 558/2230 | 25.0% | 1.25x |
| `volume_increase_ge_60A3` | 111/582 | 19.1% | 456/2230 | 20.4% | 0.93x |
| `proline_introduced` | 0/582 | 0.0% | 0/2230 | 0.0% | - |
| `in_annotated_domain` | 72/582 | 12.4% | 262/2230 | 11.8% | 1.05x |
| `has_mutagenesis_annotation` | 9/582 | 1.6% | 24/2230 | 1.1% | 1.44x |
| `to_hydrophobic_from_polar_or_charged` | 99/582 | 17.0% | 452/2230 | 20.3% | 0.84x |

### be3/MELJUSO - 474 fatal of 2421 changes, 21 genes

| feature | fatal with | fatal % | non-fatal with | non-fatal % | enrichment |
|---|---|---|---|---|---|
| `is_stop_gain` | 109/474 | 23.0% | 152/1947 | 7.8% | 2.95x |
| `charge_flip` | 46/474 | 9.7% | 209/1947 | 10.7% | 0.90x |
| `charge_lost` | 43/474 | 9.1% | 256/1947 | 13.2% | 0.69x |
| `buried_rsa_lt_0.25_confident` | 152/474 | 32.1% | 434/1947 | 22.3% | 1.44x |
| `volume_increase_ge_60A3` | 89/474 | 18.8% | 410/1947 | 21.1% | 0.89x |
| `proline_introduced` | 0/474 | 0.0% | 0/1947 | 0.0% | - |
| `in_annotated_domain` | 57/474 | 12.0% | 205/1947 | 10.5% | 1.14x |
| `has_mutagenesis_annotation` | 8/474 | 1.7% | 22/1947 | 1.1% | 1.49x |
| `to_hydrophobic_from_polar_or_charged` | 88/474 | 18.6% | 387/1947 | 19.9% | 0.93x |

### be3/OVCAR8 - 477 fatal of 2764 changes, 24 genes

| feature | fatal with | fatal % | non-fatal with | non-fatal % | enrichment |
|---|---|---|---|---|---|
| `is_stop_gain` | 98/477 | 20.5% | 201/2287 | 8.8% | 2.34x |
| `charge_flip` | 49/477 | 10.3% | 235/2287 | 10.3% | 1.00x |
| `charge_lost` | 45/477 | 9.4% | 310/2287 | 13.6% | 0.70x |
| `buried_rsa_lt_0.25_confident` | 149/477 | 31.2% | 531/2287 | 23.2% | 1.34x |
| `volume_increase_ge_60A3` | 87/477 | 18.2% | 471/2287 | 20.6% | 0.89x |
| `proline_introduced` | 0/477 | 0.0% | 0/2287 | 0.0% | - |
| `in_annotated_domain` | 62/477 | 13.0% | 257/2287 | 11.2% | 1.16x |
| `has_mutagenesis_annotation` | 9/477 | 1.9% | 25/2287 | 1.1% | 1.73x |
| `to_hydrophobic_from_polar_or_charged` | 87/477 | 18.2% | 450/2287 | 19.7% | 0.93x |

### be4/A375 - 320 fatal of 2201 changes, 18 genes

| feature | fatal with | fatal % | non-fatal with | non-fatal % | enrichment |
|---|---|---|---|---|---|
| `is_stop_gain` | 42/320 | 13.1% | 197/1881 | 10.5% | 1.25x |
| `charge_flip` | 38/320 | 11.9% | 185/1881 | 9.8% | 1.21x |
| `charge_lost` | 35/320 | 10.9% | 223/1881 | 11.9% | 0.92x |
| `buried_rsa_lt_0.25_confident` | 80/320 | 25.0% | 396/1881 | 21.1% | 1.19x |
| `volume_increase_ge_60A3` | 62/320 | 19.4% | 403/1881 | 21.4% | 0.90x |
| `proline_introduced` | 0/320 | 0.0% | 0/1881 | 0.0% | - |
| `in_annotated_domain` | 39/320 | 12.2% | 173/1881 | 9.2% | 1.32x |
| `has_mutagenesis_annotation` | 5/320 | 1.6% | 18/1881 | 1.0% | 1.63x |
| `to_hydrophobic_from_polar_or_charged` | 61/320 | 19.1% | 382/1881 | 20.3% | 0.94x |


---

## Is the low score the features' fault or the labels'?

An MCC of 0.12 is low, and it matters a great deal which of two reasons explains it.
If the **features** are weak, the bar is honest and an agent that reasons well should clear it.
If the **labels** are too noisy, then no method can score well, including a perfect one, and the
box cannot tell a good agent from a mediocre one - it would emit numbers that look like
measurements and are not.

The two are separated by an experiment that changes only the label quality and leaves the
features untouched. Each change's log fold change is the mean over however many guides happened
to target it, so a change backed by several guides has had some of that noise averaged away.
If the score RISES on better-measured changes, the shortfall was label noise.

**80.5% of rows rest on a single guide.** Guide counts: 1 guide: 17634, 2 guides: 3498, 3 guides: 667, 4 guides: 89, 5 guides: 12.

| subset | scorable pairs | physics | annotation | both | stop-gain only |
|---|---|---|---|---|---|
| all changes (the headline) | 135 | +0.120 | +0.076 | +0.126 | +0.073 |
| changes measured by >=2 guides | 20 | +0.298 | +0.293 | +0.325 | +0.320 |
| changes measured by >=3 guides | 0 | - | - | - | - |
| only residues with confident structure (pLDDT>=70) | 97 | +0.098 | +0.072 | +0.117 | +0.055 |
| confident structure AND >=2 guides | 4 | +0.338 | +0.048 | +0.322 | +0.094 |
| MISSENSE only (stop-gains removed) | 123 | +0.091 | +0.030 | +0.094 | - |
| missense only + confident structure | 87 | +0.089 | +0.029 | +0.105 | - |
| missense only + >=2 guides | 7 | +0.198 | +0.067 | +0.255 | - |

### What this says

**1. Label noise is roughly halving the measurable score.** Restricting to changes measured by
at least two guides raises physics from +0.120 to +0.298, on identical features. The labels, not
the physics, are the binding constraint. But the subset that survives is small and nothing at
all survives at three guides, so this is a diagnosis, not a usable fix.

**2. Most of the headline score is carried by stop-gains.** Remove them and physics falls to
+0.091 while annotation falls to +0.030 and the stop-gain predictor becomes constant, so its
score is undefined rather than zero. Since the project's actual question is which amino-acid CHANGES
are fatal, **+0.09 is the honest bar for the task we care about** - and a bar that low is easy to
clear by luck, which makes per-protein variance as important to report as the mean.

**3. Physics beats curated annotation on missense by about three times** (+0.091 against +0.030).
That is direct support for D-014: chemistry plus burial is the stronger shortcut, and it is the
one an agent has to beat. Note this is the *average* case - D-302 showed the opposite at TFRC's
disordered motif, where physics has no usable input and annotation carries everything. Reporting
only the mean would hide that.

### The consequence for the box, which is a decision for Amit

With 80% of labels resting on one guide, the box's ability to separate a good agent from a
mediocre one is limited by the screen, not by the agents. Three options, not mutually exclusive:

- **Restrict the graded set to better-measured changes.** Cleanest, but at >=2 guides only 20 of
  135 gene x cell-line pairs remain scorable, which is probably too few.
- **Score on the continuous log fold change (task 2, Spearman) rather than the binary label.**
  Thresholding throws away information and converts noise near the cut into label errors; a rank
  correlation on the raw values keeps it.
- **Report per-protein variance and a noise ceiling beside every score**, so a result is read
  against what the data can support rather than against 1.0.

