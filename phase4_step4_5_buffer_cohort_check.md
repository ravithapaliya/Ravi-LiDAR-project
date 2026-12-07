# Phase 4 · Sub-step 4.5 — 50 m buffer check and cohort-window sensitivity (Model 2, dV_it)

Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to the 2002 `Tree_ID` cohort, `step4_1_panel_ready_2025.csv` and the 20 m Dbuild layer · City of Charlotte boundary. No regression is re-specified here beyond a per-window difference in means; no figure was produced.

## 1. Is there a 50 m building volume density, D_it,50m?

**No.** The framework carries one building-volume-density product, and it is built on exact 20 m circular buffers:

| evidence | value |
|---|---|
| `Charlotte_Cohort_Dbuild_2002_2025.shp` fields | Buf_Area_m, D_build_20, D_build__1, D_build__2, D_build__3, D_build__4, D_build__5, dD_02_07, dD_07_12, dD_12_17, dD_17_23, dD_23_25 |
| rows / CRS | 83,937 / EPSG:2264 |
| `Buf_Area_m` | 1,254.62 m² at every stem (π·20² = 1,256.64 m², a 0.16 % polygon-vertex difference; min 1,254.62, max 1,254.62) |
| buffer layers present | `Charlotte_Master_Cohort_20m_Buffers.shp`, `Charlotte_Cohort_20m_Buffers_2025.shp` only |
| 50 m files in `ravi1\data_tables` or `Charlotte_only_Framework_results` | none |
| 50 m buffer code paths | none (the only buffers in the codebase are the 20 m stressor buffers and the 150 m / 100 m Phase 2 exclusion buffers, which are not building-density layers) |

No column in `step4_1_panel_ready_2025.csv` other than `D_start`, `D_lag`, `D_it` exists for building density, and all three are the 20 m values.

A 50 m density could only be created by a new extraction: 50 m buffers around the 27,553 matched stems plus the per-year building volume inside them (the 20 m layer came from a LiDAR/building-footprint run, not from a formula). Multiplying the 20 m value by (50/20)² = 6.25 is not a derivation — it asserts uniform building density across the annulus, which is exactly the kind of fabricated covariate this study rules out — so it is refused here. Until that extraction exists, Model 2 has one buffer radius and the 50 m contrast cannot be reported.

## 2. What the 20 m buffer gives (Model 2, carried forward)

Treated × D_it,20m = **+0.1380 m³/yr per m³/m²** (cluster SE 0.0910, p = 0.129); R² 0.1051, 31,238 rows, 2,592 treated, 5,275 blocks. Unweighted +0.1825 (p = 0.055), D ≤ p99 +0.1790 (p = 0.185), 2017–2023 dropped +0.1554 (p = 0.514) — same direction, never significant, and below the 0.2547 minimum detectable effect.

Because there is no 50 m layer, this sub-step cannot say whether the 20 m interaction survives a wider buffer. That comparison is open, and it is the one check a reviewer is most likely to ask for.

## 3. Cohort-window volumetric patterns, 2007–2023

Model 2 sample (`dV_it` measured, 2007–2023, D and controls present): 31,238 rows over 18,506 stems.

| window | treated rows | control rows | raw control:treated | CEM-weighted control | weighted control:treated |
|---|---|---|---|---|---|
| 2007-2012 | 259 | 5,495 | 21.22 : 1 | 239.1 | 0.92 : 1 |
| 2012-2017 | 361 | 9,400 | 26.04 : 1 | 573.2 | 1.59 : 1 |
| 2017-2023 | 1,972 | 13,751 | 6.97 : 1 | 2,171.9 | 1.10 : 1 |

| window | treated median dV | control median dV | treated mean | control mean |
|---|---|---|---|---|
| 2007-2012 | -0.23 | +0.89 | -1.38 | +2.28 |
| 2012-2017 | +0.00 | +0.26 | -1.46 | +0.95 |
| 2017-2023 | -0.67 | -0.16 | -3.04 | -1.22 |

Difference in means (treated − control), block-clustered:

| window | raw diff (m³/yr) | SE | p | CEM-weighted diff | SE | p |
|---|---|---|---|---|---|---|
| 2007-2012 | -3.659 | 0.320 | 0.000 | -3.120 | 0.343 | 0.000 |
| 2012-2017 | -2.413 | 0.357 | 0.000 | -2.434 | 0.360 | 0.000 |
| 2017-2023 | -1.823 | 0.172 | 0.000 | -2.058 | 0.170 | 0.000 |

Every weighted difference is negative and significant: treated crowns add less volume than their matched controls in all three windows (−3.12, −2.43, −2.06 m³/yr), which is the same direction and similar size to the Model 2 treated main effect (−2.26 m³/yr). The interaction with density is the term that is not distinguishable from zero, not the level difference.

Cohort-specific treated × D from the Model 2 fit (one interaction per window, D_it,20m):

| window | estimate (m³/yr per m³/m²) | cluster SE | p | treated rows |
|---|---|---|---|---|
| 2007-2012 | +0.0977 | 0.1910 | 0.609 | 259 |
| 2012-2017 | -0.0641 | 0.2861 | 0.823 | 361 |
| 2017-2023 | +0.1405 | 0.0989 | 0.155 | 1,972 |

## 4. Balance and size notes

- The raw control pools are far larger than the treated arms (5,495 to 13,751 controls against 259 to 1,972 treated), so no raw contrast is read as a group comparison. After CEM weighting the control total sits at 0.92 : 1, 1.59 : 1 and 1.10 : 1 of the treated count; the 2012–2017 window is the least balanced of the three after weighting and its contrast is the least comparable pair, which is why its cohort term is reported as texture rather than evidence.
- Even weighted, the 2007–2012 and 2012–2017 windows hold only a few hundred treated crowns each, so their cohort terms are descriptive texture; the 2017–2023 window supplies about three quarters of the treated volumetric rows and is the only cohort capable of carrying a test.
- Median dV_it is negative for both arms in 2017–2023 (−0.67 treated, −0.16 control), which is the documented hull re-derivation, not measured volume loss; the window fixed effect absorbs the common part and the 2017–2023-dropped robustness fit in Model 2 is the check that the interaction sign does not depend on that window (+0.1554, p = 0.514).
- All growth values remain signed (later minus earlier); no abs() or modulus is applied anywhere in this check, no 2002 volumetric baseline and no 2025 volume is created, and the 2023–2025 window stays excluded.
