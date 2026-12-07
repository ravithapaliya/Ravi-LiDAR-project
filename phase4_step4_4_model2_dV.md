# Phase 4 · Sub-step 4.4 — Model 2, volumetric growth dV_it

Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to the 2002 `Tree_ID` cohort and `step4_1_panel_ready_2025.csv` · City of Charlotte boundary. Model 2 only; Model 1 is reported separately and no figure was produced.

## 1. Estimation sample and 2007–2023 coverage

Panel: 51,822 (Tree_ID, window) rows over 27,553 stems. Rows with a measured signed `dV_it`: **37,811** (73.0 %), of which **3,360** treated. After requiring D, lagged D, SVF, pavement and the categorical controls: **31,238 rows**, 18,506 stems, **2,592 treated**.

| window | treated dV rows | treated with D | control dV rows | rows in model |
|---|---|---|---|---|
| 2007-2012 | 298 | 259 | 6,576 | 5,754 |
| 2012-2017 | 471 | 361 | 11,415 | 9,761 |
| 2017-2023 | 2,591 | 1,972 | 16,460 | 15,723 |
| 2023-2025 | 0 | 0 | 0 | 0 (no measured 2025 volume) |

CEM weights in this sample sum to 2,592 treated and **2,984.2 weighted control** (the 5,001 vs 5,001.0 balance was built on the full matched pool). Kish effective n 9,186 from 31,238 rows; 5,275 blocks, of which 1,245 hold a treated row.

Observed medians of dV_it (m³/yr), by window and arm:

| window | treated median | control median | treated mean | control mean |
|---|---|---|---|---|
| 2007-2012 | -0.23 | +0.89 | -1.38 | +2.28 |
| 2012-2017 | +0.00 | +0.26 | -1.46 | +0.95 |
| 2017-2023 | -0.67 | -0.16 | -3.04 | -1.22 |

## 2. Estimates (cluster-robust on 250 m block id)

`dV_it = b0 + b1 Treated_i + b2 D_it + b3 (Treated_i x D_it) + b4 D_(i,t-1) + b5 SVF_it + b6 Pct_Pavement_it + window FE + LCZ FE + functional-group FE`, WLS with the per-window CEM weight.

| term | estimate | cluster SE | t | p | 95 % CI |
|---|---|---|---|---|---|
| const | +0.8028 | 0.3119 | +2.57 | 0.010* | [+0.1916, +1.4141] |
| treated | -2.2616 | 0.1834 | -12.33 | 0.000*** | [-2.6212, -1.9021] |
| treated_x_D | +0.1380 | 0.0910 | +1.52 | 0.129 | [-0.0403, +0.3163] |
| D_it | -0.0142 | 0.0379 | -0.37 | 0.708 | [-0.0885, +0.0601] |
| D_lag | +0.0768 | 0.0723 | +1.06 | 0.288 | [-0.0648, +0.2184] |
| SVF_it | +0.1137 | 0.2657 | +0.43 | 0.669 | [-0.4071, +0.6345] |
| Pct_Pavement_it | +1.3671 | 0.1759 | +7.77 | 0.000*** | [+1.0224, +1.7118] |
| window_2012-2017 | -0.2391 | 0.2194 | -1.09 | 0.276 | [-0.6692, +0.1910] |
| window_2017-2023 | -2.0082 | 0.1875 | -10.71 | 0.000*** | [-2.3758, -1.6406] |
| LCZ_11 | -2.9880 | 0.5523 | -5.41 | 0.000*** | [-4.0703, -1.9056] |
| LCZ_other | +1.1827 | 0.5560 | +2.13 | 0.033* | [+0.0931, +2.2724] |
| func_group_other | +1.2996 | 0.4644 | +2.80 | 0.005** | [+0.3894, +2.2099] |

Main interaction **Treated x D_it = +0.1380 m³/yr per (m³/m²)** (SE 0.0910, p = 0.129), i.e. +0.0138 m³/yr per 0.1 m³/m² and +0.0686 m³/yr across the observed interquartile range of D (0.497 m³/m²).

The treated main effect is **-2.2616 m³/yr** (SE 0.1834, p = 0.000), so matched treated crowns add less volume than controls where building density is zero; the interaction would close that gap only at D = 16.39 m³/m², above the 99th percentile of D in this sample (4.26), so inside the observed data the treated arm stays below the control arm at every density.

The pavement coefficient is +1.3671 m³/yr per unit share of buffer paved here and -0.3167 m/yr in Model 1, so the two outcomes do not carry one shared pavement mechanism and should not be read as agreeing on its sign.

| model | treated x D | cluster SE | p | n rows | n treated | n clusters | R² |
|---|---|---|---|---|---|---|---|
| weighted (main) | +0.1380 | 0.0910 | 0.129 | 31,238 | 2,592 | 5,275 | 0.1051 |
| unweighted | +0.1825 | 0.0950 | 0.055 | 31,238 | 2,592 | 5,275 | 0.0815 |
| weighted, D ≤ p99 | +0.1790 | 0.1350 | 0.185 | 30,925 | 2,557 | 5,264 | 0.1054 |
| weighted, 2017–2023 dropped | +0.1554 | 0.2381 | 0.514 | 15,515 | 620 | 4,256 | 0.0857 |

Cohort-specific treated x D terms (reported, not relied on):

| cohort term | estimate | cluster SE | p | treated rows used |
|---|---|---|---|---|
| T_2007-2012_x_D | +0.0977 | 0.1910 | 0.609 | 259 |
| T_2012-2017_x_D | -0.0641 | 0.2861 | 0.823 | 361 |
| T_2017-2023_x_D | +0.1405 | 0.0989 | 0.155 | 1,972 |

## 3. Fit, collinearity and power

- R² 0.1051; adjusted R² 0.1048; cluster-robust F 52.17 (p = 7.24e-110).
- Residual SD 2.009 m³/yr; dV_it SD 5.668 m³/yr; weighted mean dV_it -1.440 m³/yr.
- Clusters: 5,275 blocks; largest holds 328 rows; 18.8 % hold one row.
- Max VIF 1.95 (window_2017-2023); D_it 1.52, D_lag 1.45.
- Treated rows per parameter: 2,592 against 12.
- Minimum detectable interaction at 80 % power (α = 0.05): 0.2547 m³/yr per (m³/m²) (0.0255 per 0.1 m³/m²); observed +0.1380, so the estimate is below the detectable threshold.

Residuals by window (weighted sample):

| window | rows | mean residual | SD residual | treated rows |
|---|---|---|---|---|
| 2007-2012 | 5,754 | +1.040 | 4.627 | 259 |
| 2012-2017 | 9,761 | +0.130 | 5.811 | 361 |
| 2017-2023 | 15,723 | -0.093 | 5.490 | 1,972 |

Categorical coding: LCZ {6: 29879, 11: 1333, 8: 26}, functional groups {0: 31199, 1: 16, 4: 15, 2: 6, 3: 2}; levels under 50 rows are collapsed into one 'other' indicator with the most frequent level as reference.

## 4. Audit rules respected

- `dV_it` is signed (later minus earlier) over interval years; no abs() and no modulus on growth.
- Volumes are measured 3-D hull volumes with the pooled 0.2215 fill reference; the 0.50 synthetic layer is not used.
- 2023–2025 is excluded (no measured 2025 volume, nothing invented) and no 2002 volumetric baseline is created; the first window is 2007–2012.
- The 35.3147× ft³-as-m³ `Vol_*_m` / `dV_*` columns and the superseded `H_2025_m` / static `pct_pavement_*` columns of `step1_2_growth_2002_2025.csv` are not read, and the empty `first_treat_interval` column is not read.
- 2025 SVF does not enter Model 2 because the 2023–2025 window is excluded, so every SVF_it here is a measured value.

## 5. Outputs

- `H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\phase4_model2_dV_estimates.csv` — coefficients for the four specifications.
- `H:\MYPHDRESEARCHOUTPUTS\ravi1\phase4_step4_4_model2_dV.md` — this log.
- No figure, JPG or PNG was created in this sub-step.

## 6. Interpretation limits

- Only 2,592 treated rows carry a volumetric outcome, so the interaction is a low-power estimate: read the sign and the sign of the confounders, not a precise suppression magnitude.
- Median dV_it is negative for both arms in 2017–2023, which is the documented hull re-derivation rather than measured tree loss; window effects absorb the common part, but the 2017–2023 window is reported separately in the robustness block for that reason.
- D_it is missing for part of the matched pool (17 % of all panel rows), so the sample is the subset with a Dbuild record; the 2017 D level dips against 2012 and 2023, which window effects absorb but do not explain.
