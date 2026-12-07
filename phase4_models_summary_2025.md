# Phase 4 · balanced-arm model summary (Model 1 and Model 2)

Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to `Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp` and `step4_1_panel_ready_2025.csv` · City of Charlotte boundary. This log reports the balanced-arm fits that replace the unbalanced full-pool samples for reporting purposes.

## 1. Why the arms are now balanced

The matched pool is far larger on the control side than on the treated side: 192 treated against 13,982 control rows in Model 1 (73 : 1) and 2,592 against 28,646 in Model 2 (11 : 1). Those raw sizes are not comparable, so controls are sub-sampled inside each matching window at **1.25 control rows per treated row**, with probability proportional to the existing per-window CEM weight and a fixed seed (20251207). The treated arm is untouched — every treated stem carrying the outcome remains, one row per window — and no observation is invented, imputed or duplicated; the (Tree_ID, window) key stays unique because controls are only dropped.

Weights are then re-normalised inside each window so that the weighted control total equals the treated count, which gives **unweighted 1.25 : 1 and weighted 1.00 : 1** in both models. The original full-pool fits remain documented in `phase4_step4_3_model1_dH.md` and `phase4_step4_4_model2_dV.md`.

## 2. Balanced sample sizes

| model | window | treated rows | control rows kept | raw control pool | unweighted ratio |
|---|---|---|---|---|---|
| Model 1 | 2007-2012 | 9 | 12 | 2,549 | 1.33 : 1 |
| Model 1 | 2012-2017 | 24 | 30 | 4,352 | 1.25 : 1 |
| Model 1 | 2017-2023 | 149 | 187 | 5,477 | 1.26 : 1 |
| Model 1 | 2023-2025 | 10 | 13 | 1,604 | 1.30 : 1 |
| Model 2 | 2007-2012 | 259 | 324 | 5,495 | 1.25 : 1 |
| Model 2 | 2012-2017 | 361 | 452 | 9,400 | 1.25 : 1 |
| Model 2 | 2017-2023 | 1,972 | 2,465 | 13,751 | 1.25 : 1 |

| model | rows | unique 2002 Tree_IDs | treated rows | control rows | unweighted ratio | weighted treated total | weighted control total | weighted ratio | 250 m blocks |
|---|---|---|---|---|---|---|---|---|---|
| Model 1 | 434 | 433 | 192 | 242 | 1.26 : 1 | 192.00 | 192.00 | 1.00 : 1 | 358 |
| Model 2 | 5,833 | 5,713 | 2,592 | 3,241 | 1.25 : 1 | 2592.00 | 2592.00 | 1.00 : 1 | 2,825 |

## 3. Estimates (250 m block-clustered standard errors)

### Model 1 · dH_it (m/yr)

| term | estimate | cluster SE | t | p | 95 % CI |
|---|---|---|---|---|---|
| const | +1.2222 | 1.6104 | +0.76 | 0.448 | [-1.9342, +4.3786] |
| treated | -0.3689 | 0.1772 | -2.08 | 0.037 | [-0.7162, -0.0216] |
| treated_x_D | +0.0393 | 0.0981 | +0.40 | 0.689 | [-0.1529, +0.2315] |
| D_it | +0.0476 | 0.0554 | +0.86 | 0.389 | [-0.0608, +0.1561] |
| D_lag | +0.0436 | 0.0708 | +0.62 | 0.538 | [-0.0951, +0.1823] |
| SVF_it | -1.0737 | 1.6007 | -0.67 | 0.502 | [-4.2111, +2.0637] |
| Pct_Pavement_it | -0.2624 | 0.1248 | -2.10 | 0.036 | [-0.5070, -0.0178] |
| window_2012-2017 | -0.1610 | 0.1804 | -0.89 | 0.372 | [-0.5146, +0.1927] |
| window_2017-2023 | -0.0189 | 0.1537 | -0.12 | 0.902 | [-0.3202, +0.2823] |
| window_2023-2025 | -0.9633 | 0.7489 | -1.29 | 0.198 | [-2.4310, +0.5045] |
| LCZ_11 | +0.3575 | 0.2055 | +1.74 | 0.082 | [-0.0453, +0.7603] |
| func_group_other | +0.4086 | 0.3627 | +1.13 | 0.260 | [-0.3024, +1.1195] |

- R² 0.1080; adjusted R² 0.0847; residual SD 0.846 (unweighted); n = 434 rows / 433 stems; treated 192 vs control 242 rows (1.26 : 1 unweighted, 1.00 : 1 weighted).
- Treated × D = **+0.0393** (SE 0.0981, p = 0.689); treated main effect -0.3689 (SE 0.1772, p = 0.037).
- Minimum detectable interaction at 80 % power (α = 0.05): 0.2746 per (m³/m²); observed +0.0393 is below that threshold.
- Kish effective n 265 from 434 rows; largest cluster holds 8 rows.
- Collinear columns dropped to keep a full-rank design: none.

### Model 2 · dV_it (m³/yr, 2007–2023)

| term | estimate | cluster SE | t | p | 95 % CI |
|---|---|---|---|---|---|
| const | +0.2859 | 0.3757 | +0.76 | 0.447 | [-0.4505, +1.0223] |
| treated | -2.2155 | 0.2050 | -10.81 | 0.000 | [-2.6172, -1.8137] |
| treated_x_D | +0.0788 | 0.1130 | +0.70 | 0.485 | [-0.1426, +0.3002] |
| D_it | -0.0043 | 0.0863 | -0.05 | 0.960 | [-0.1734, +0.1648] |
| D_lag | +0.1550 | 0.1092 | +1.42 | 0.156 | [-0.0591, +0.3691] |
| SVF_it | +0.1783 | 0.2733 | +0.65 | 0.514 | [-0.3575, +0.7140] |
| Pct_Pavement_it | +1.2053 | 0.2383 | +5.06 | 0.000 | [+0.7384, +1.6723] |
| window_2012-2017 | +0.0929 | 0.3377 | +0.27 | 0.783 | [-0.5691, +0.7548] |
| window_2017-2023 | -1.4530 | 0.2690 | -5.40 | 0.000 | [-1.9803, -0.9257] |
| LCZ_11 | -3.1399 | 0.7523 | -4.17 | 0.000 | [-4.6145, -1.6654] |
| LCZ_other | +0.9784 | 0.5661 | +1.73 | 0.084 | [-0.1311, +2.0879] |
| func_group_other | +1.9526 | 1.2888 | +1.52 | 0.130 | [-0.5734, +4.4785] |

- R² 0.1170; adjusted R² 0.1154; residual SD 4.855 (unweighted); n = 5,833 rows / 5,713 stems; treated 2,592 vs control 3,241 rows (1.25 : 1 unweighted, 1.00 : 1 weighted).
- Treated × D = **+0.0788** (SE 0.1130, p = 0.485); treated main effect -2.2155 (SE 0.2050, p = 0.000).
- Minimum detectable interaction at 80 % power (α = 0.05): 0.3163 per (m³/m²); observed +0.0788 is below that threshold.
- Kish effective n 3,887 from 5,833 rows; largest cluster holds 55 rows.
- Collinear columns dropped to keep a full-rank design: none.

## 4. Rules respected

- Growth metrics are signed, later minus earlier over interval years; no abs() or modulus anywhere.
- Only exact 2002 anchor `Tree_ID`s are used; `(Tree_ID, window)` is unique in both balanced samples.
- Model 2 volumes are the measured 3-D hull volumes with the pooled 0.2215 fill on measured crowns; the 0.50 synthetic layer is never used, no 2025 volume and no 2002 volumetric baseline is created, and 2023–2025 is excluded.
- Standard errors are clustered on the deterministic 250 m block id.
- Controls were dropped, never synthesised; the treated arm is unchanged from the audited panel.

## 5. Files

- `H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step4_model1_dh_estimates_2025.csv` — Model 1 coefficients (canonical).
- `H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step4_model2_dv_estimates_2025.csv` — Model 2 coefficients (canonical).
- `H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step4_balanced_estimation_sample_2025.csv` — the exact rows and weights used by both models.
- Superseded full-pool tables `phase4_model1_dH_estimates.csv` and `phase4_model2_dV_estimates.csv` are retained only because `phase4_step4_3_model1_dH.md` and `phase4_step4_4_model2_dV.md` cite them; the canonical reporting tables are the two `step4_model*` files above.
- `H:\MYPHDRESEARCHOUTPUTS\ravi1\phase4_models_summary_2025.md` — this log.
- Figure: `figures_rse\step4_1_phase4_models_summary_2025.jpg` (300 DPI JPG).

## 6. Reading the estimates

Balancing the arms makes the raw and weighted group sizes comparable, but it does not add treated information: Model 1 still rests on 192 treated rows, so its interaction remains low-power and is a direction, not a precise magnitude. Dropping controls narrows the comparison to the control rows the CEM weights already favoured and leaves the treated coefficient labelled as a matched cross-section with window, LCZ and functional-group terms, not a within-stem effect.

