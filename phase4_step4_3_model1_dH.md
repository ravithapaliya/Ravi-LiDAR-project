# Phase 4 · Sub-step 4.3 — Model 1, vertical growth dH_it

Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to the 2002 `Tree_ID` cohort and `step4_1_panel_ready_2025.csv` · City of Charlotte boundary. This sub-step estimates Model 1 only; Model 2 was not run and no figure was produced.

## 1. Estimation sample and dH_it sparsity

Panel file: 51,822 (Tree_ID, window) rows over 27,553 stems; 5,001 treated rows, 46,821 control rows.

Rows with a measured signed `dH_it`: **16,536** (31.9 % of the panel), of which **244** treated and 16,292 control. Requiring `D_it` and `D_lag` leaves **14,174** rows, **192** treated.

| window | treated dH rows | treated with D | control dH rows |
|---|---|---|---|
| 2007-2012 | 11 | 9 | 3,003 |
| 2012-2017 | 31 | 24 | 5,139 |
| 2017-2023 | 188 | 149 | 6,334 |
| 2023-2025 | 14 | 10 | 1,816 |

Treated stems with dH are spread over 206 of the 6,964 blocks, so the treated arm contributes very few independent 250 m clusters. Kish effective sample of the weighted dH sample: 4,097 from 14,174 rows.

In this estimation sample the CEM weights sum to 192 treated and **1,125.7 weighted control**, not 5,001 vs 5,001.0: the balance was built on the full matched pool, and the measured-height sample keeps a smaller share of the treated arm (3.8 %) than of the control arm (22.5 % of the weighted control total). The weights are still the design weights, but they no longer equalize the effective arm sizes in this sample, which is a further reason to read the interaction as directional.

## 2. Estimates (cluster-robust on 250 m block id)

Estimating equation: `dH_it = b0 + b1 Treated_i + b2 D_it + b3 (Treated_i x D_it) + b4 D_(i,t-1) + b5 SVF_it + b6 Pct_Pavement_it + window FE + LCZ FE + functional-group FE`, fitted by WLS with the per-window CEM weight and standard errors clustered on `block_id_250m`.

| term | estimate | cluster SE | t | p | 95 % CI |
|---|---|---|---|---|---|
| const | +2.6205 | 1.1513 | +2.28 | 0.023* | [+0.3640, +4.8770] |
| treated | -0.5802 | 0.1525 | -3.80 | 0.000*** | [-0.8790, -0.2813] |
| treated_x_D | +0.1090 | 0.0655 | +1.66 | 0.096 | [-0.0194, +0.2374] |
| D_it | +0.0049 | 0.0066 | +0.74 | 0.461 | [-0.0080, +0.0177] |
| D_lag | +0.0087 | 0.0140 | +0.62 | 0.534 | [-0.0188, +0.0363] |
| SVF_it | -2.1673 | 1.1563 | -1.87 | 0.061 | [-4.4336, +0.0990] |
| Pct_Pavement_it | -0.3167 | 0.0481 | -6.58 | 0.000*** | [-0.4110, -0.2224] |
| window_2012-2017 | -0.2744 | 0.0445 | -6.16 | 0.000*** | [-0.3616, -0.1871] |
| window_2017-2023 | -0.2531 | 0.0390 | -6.48 | 0.000*** | [-0.3296, -0.1765] |
| window_2023-2025 | -0.5466 | 0.3827 | -1.43 | 0.153 | [-1.2967, +0.2035] |
| LCZ_11 | +0.2867 | 0.0701 | +4.09 | 0.000*** | [+0.1494, +0.4241] |
| LCZ_other | -0.1166 | 0.0437 | -2.67 | 0.008** | [-0.2023, -0.0310] |
| func_group_other | -0.1283 | 0.1105 | -1.16 | 0.246 | [-0.3449, +0.0884] |

Main interaction **Treated x D_it = +0.1090 m/yr per (m³/m²)** (SE 0.0655, p = 0.096), i.e. +0.0109 m/yr per 0.1 m³/m², and +0.0542 m/yr across the observed interquartile range of D (0.497 m³/m²).

The treated main effect is **-0.5802 m/yr** (SE 0.1525, p = 0.000): matched treated crowns grow more slowly than their controls where building density is zero; the interaction closes that gap only at D = 5.32 m³/m², above the 99th percentile of D in the estimation sample (3.97), so inside the observed data the treated arm stays below the control arm at every density.

| model | treated x D | cluster SE | p | n rows | n treated | n clusters | R² |
|---|---|---|---|---|---|---|---|
| weighted (main) | +0.1090 | 0.0655 | 0.096 | 14,174 | 192 | 3,248 | 0.0923 |
| unweighted | +0.1316 | 0.0647 | 0.042 | 14,174 | 192 | 3,248 | 0.1230 |
| weighted, D ≤ p99 | +0.1289 | 0.0848 | 0.128 | 14,032 | 189 | 3,234 | 0.0931 |

Cohort-specific treated x D terms (thin cells, reported not relied on):

| cohort term | estimate | cluster SE | p | treated rows used |
|---|---|---|---|---|
| T_2007-2012_x_D | +0.4749 | 0.2915 | 0.103 | 9 |
| T_2012-2017_x_D | +0.2837 | 0.2511 | 0.259 | 24 |
| T_2017-2023_x_D | +0.0305 | 0.0449 | 0.496 | 149 |
| T_2023-2025_x_D | +1.5433 | 0.9289 | 0.097 | 10 |


Categorical coding: LCZ levels present {6: 13110, 11: 1063, 8: 1}; functional groups {0: 14164, 4: 7, 1: 2, 2: 1}. Levels under 50 rows (LCZ 8 has 1 row; functional groups 1, 2 and 4 hold 10 rows) are collapsed into a single 'other' indicator, so no dummy is fitted on one or two observations. The most frequent level of each is the reference.

## 3. Fit and diagnostics

- R² 0.0923; adjusted R² 0.0916; cluster-robust F 137.04 (p = 4.9e-278).
- Residual SD 0.215 m/yr; dH_it SD in sample 0.771 m/yr; weighted mean dH_it 0.143 m/yr.
- Clusters: 3,248 blocks; largest block holds 416 rows; 31.3 % of blocks hold a single row.
- Max VIF among regressors: 2.40 (window_2023-2025); D_it VIF 1.48 and D_lag VIF 1.48, the pair a one-wave lag implies. No variance-inflation problem remains after collapsing the one-row categorical levels.
- Treated rows per estimated parameter: 192 treated rows against 13 parameters; the interaction is identified from cross-sectional D variation inside the treated rows, not from within-stem change.
- Minimum detectable interaction at 80 % power (α = 0.05): 0.1834 m/yr per (m³/m²), i.e. 0.0183 m/yr per 0.1 m³/m². The observed point estimate (+0.1090) is below that threshold.

Residual checks by window (weighted sample):

| window | rows | mean residual (m/yr) | SD residual | treated rows |
|---|---|---|---|---|
| 2007-2012 | 2,558 | +0.088 | 0.550 | 9 |
| 2012-2017 | 4,376 | +0.021 | 0.470 | 24 |
| 2017-2023 | 5,626 | -0.019 | 0.606 | 149 |
| 2023-2025 | 1,614 | +0.355 | 1.513 | 10 |

## 4. Audit rules respected

- `dH_it` is built from measured `H_<year>_m` waves only, signed, divided by interval years; no abs() and no modulus on growth.
- The superseded `H_2025_m` / `dH_2023_2025` and the static `pct_pavement_*` columns of `step1_2_growth_2002_2025.csv` are not read; the empty `first_treat_interval` column is not read.
- No height is imputed: a stem enters a window only with both waves measured, so treated coverage is the 244 rows reported above.
- No 2002 volumetric baseline and no 2025 volume enter this model (Model 1 uses height only).
- `SVF_it` is the window-end value; for 2023–2025 it is the modelled 2025 value and that window is flagged as such, not called measured.

## 5. Outputs

- `H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\phase4_model1_dH_estimates.csv` — every coefficient for the three main specifications.
- `H:\MYPHDRESEARCHOUTPUTS\ravi1\phase4_step4_3_model1_dH.md` — this log.
- No figure, JPG or PNG was created in this sub-step.

## 6. What this does and does not support

- The treated arm has 192 usable rows in 162 blocks, so the interaction is estimated with low power and should be read as a direction, not a precise suppression magnitude.
- Cohort-specific terms are dominated by 2017–2023 (the only cohort with more than a few dozen treated dH rows); the 2007–2012, 2012–2017 and 2023–2025 terms rest on 11, 31 and 14 rows and cannot carry an inference.
- Because each treated stem contributes one window, stem fixed effects are not identified for the interaction; the estimate is a matched cross-section with window, LCZ and functional-group controls.
