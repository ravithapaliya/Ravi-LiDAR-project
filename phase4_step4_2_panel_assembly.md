# Phase 4 · Sub-step 4.2 — Per-window CEM weights, 250 m blocks, clean panel

Charlotte, NC 2002 tree cohort · EPSG:2264 (1 m = 3.28084 ft; ft → m × 0.3048;
ft² → m² × 0.09290304; ft³ → m³ × 0.0283168) · anchored to
`Charlotte_only_Framework_results\Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp`
and `ravi1\data_tables\step3_2_cem_matched_2025.csv` · City of Charlotte boundary.

Scope: this sub-step assembles the panel only. No Model 1 or Model 2 regression
was estimated, no standard error was computed, and no figure or image was
produced. Every input was opened by exact path; no drive-wide scan was run and
nothing is grouped by postal area.

Builder script: `ravi1\codes\step4_0_build_panel_ready_2025.py`

---

## 1. Per-window CEM weights w_(i,window)

The published matched table stores one weight per Tree_ID, summed over the
matched cohorts a control serves (`n_cohorts` 1–4), and keeps only the
alphabetically first window as `matched_cohort`. A staggered panel needs the
weight that belongs to each (Tree_ID, window) row, so the weights were rebuilt
by **calling the Step 3.2 functions themselves** — `build_cohorts` +
`run_cem` from `codes\step3_1_2_3_staggered_cem_balance_2025.py`, with the
coarsening recorded in `step3_3_cem_balance_2025.csv` (height 1.0 m bins,
5 volume quantiles, 6 site quantiles, `SITE_BINS = 6`). This is the same code
path that produced the 5,001 vs 5,001.0 balance, not a re-implementation.

| check | result |
|---|---|
| per-window rows | 51,822 |
| duplicate (Tree_ID, window) pairs | **0** |
| matched Tree_IDs covered | 27,553 of 27,553 (5,001 treated, 22,552 control) |
| treated rows / weight | 5,001 rows, w = 1.0 exactly |
| treated row sits in its own cohort window | yes, 5,001 of 5,001 |
| Σ per-window control weight vs stored Tree_ID weight | max \|diff\| = **4.44 × 10⁻¹⁶** (machine precision), n = 22,552 |
| window count per control vs `n_cohorts` | 0 disagreements |
| representative `matched_cohort` in the published table | the earliest matched window for every control |
| control per-window weight | min 0.0017, max 3.0000, Σ = 5,001.0 |

Per-window rows are **51,822**, not 27,553, because 16,203 controls are matched
into 2–4 cohorts and therefore carry one row per window they serve. The
per-window weights are written to
`ravi1\data_tables\step4_1_panel_weights_window_2025.csv`
(`Tree_ID, window, role, w_it`).

## 2. Clean longitudinal panel

Output: `ravi1\data_tables\step4_1_panel_ready_2025.csv` — 51,822 rows, 35
columns, keyed on (Tree_ID, window).

| window | treated rows | control rows | rows |
|---|---|---|---|
| 2007–2012 | 321 | 7,134 | 7,455 |
| 2012–2017 | 884 | 13,608 | 14,492 |
| 2017–2023 | 3,664 | 21,523 | 25,187 |
| 2023–2025 | 132 | 4,556 | 4,688 |
| **total** | **5,001** | **46,821** | **51,822** |

Columns: `Tree_ID, window, start_year, end_year, n_years, role, treated, w_it,
w_control, cohort, LCZ, func_group, X_Coord, Y_Coord, block_id_250m, block_ix,
block_iy, H_start_m, H_end_m, dH_it, dH_flag, Vol_start_m3, Vol_end_m3, dV_it,
dV_flag, D_start, D_lag, D_it, D_flag, bldg_cover_start, SVF_start, SVF_it,
SVF_flag, Pct_Pavement_start, Pct_Pavement_it`.

`G_ig` comes from `cohort` in `step3_1_staggered_cohorts_2025.csv`
(2007–2012 / 2012–2017 / 2017–2023 / 2023–2025, `never_treated` for controls).
The empty `first_treat_interval` column is not read anywhere; the builder fails
loudly if it ever appears in the output.

### Outcomes (signed, no abs, no modulus)

```
dH_it = (H_<end>_m    − H_<start>_m)    / n_years      m/yr
dV_it = (Vol_<end>_m  − Vol_<start>_m)  / n_years      m³/yr
```

Heights and hull volumes come from `step2_2_validated_cohort_2025.csv`
(`H_2002…H_2025_m`, `Vol_2007…Vol_2023_m`). The volumes are measured 3-D hull
volumes whose pooled per-tree fill is the 0.2215 reference
(`step1_2_crown_volume_reference_2025.csv`: 0.2215 × measured height × measured
crown area, e.g. 28.48 m³ reference against 26.93 m³ observed hull median for
2012 controls). The 0.50 synthetic layer is not used, and neither the 0.2215
formula on an imputed 2025 crown nor any carried-forward volume is created.

### Columns excluded from the panel, and why

| excluded | reason |
|---|---|
| `step1_2_growth_2002_2025.csv` `Vol_*_m`, `dV_*` | exactly 35.3147 × the validated m³ values (= 1/0.0283168 on every row): cubic feet labelled m³, implied fill > 1 |
| its `H_2025_m`, `dH_2023_2025` | superseded 2025 series, 0 % identical to the audited heights (audit offset +0.93 m on stable controls, this table −1.61 m) |
| its `pct_pavement_*` | one static snapshot repeated for 2002–2025 |
| 2002 volumetric baseline | `Vol_2002_m` is 0 for 97.5 % of stems, so no 2002→2007 volume change exists |
| 2023–2025 volume | no measured 2025 hull volume exists; `dV_it` is left empty and flagged, not filled |

### Coverage

| column | all rows | treated | control |
|---|---|---|---|
| dH_it | 16,536 / 51,822 (31.9 %) | 244 / 5,001 (4.9 %) | 16,292 / 46,821 (34.8 %) |
| dV_it (2007–2023) | 37,811 / 51,822 (73.0 %) | 3,360 / 5,001 (67.2 %) | 34,451 / 46,821 (73.6 %) |
| D_it | 43,131 / 51,822 (83.2 %) | 3,987 / 5,001 (79.7 %) | 39,144 / 46,821 (83.6 %) |
| D_lag | 43,131 / 51,822 (83.2 %) | 3,987 / 5,001 (79.7 %) | 39,144 / 46,821 (83.6 %) |
| SVF_it | 51,822 / 51,822 (100 %) | 5,001 / 5,001 | 46,821 / 46,821 |
| Pct_Pavement_it | 51,822 / 51,822 (100 %) | 5,001 / 5,001 | 46,821 / 46,821 |
| G_ig (`cohort`) | 51,822 / 51,822 (100 %) | 5,001 | 46,821 |
| block_id_250m | 51,822 / 51,822 (100 %) | 5,001 | 46,821 |

Valid `dV_it` rows by window: 6,874 (2007–2012), 11,886 (2012–2017), 19,051
(2017–2023), 0 (2023–2025). Valid `dH_it` rows by window: 3,014 / 5,170 /
6,522 / 1,830.

Flag counts: `dH_flag` ok 16,536 and missing measured height 35,286;
`dV_flag` ok 37,811, missing hull volume 9,323, "no measured 2025 volume"
4,688; `D_flag` ok 43,131 and no D in the Dbuild layer 8,691;
`SVF_flag` measured 47,134 and "2025 SVF modelled, not measured" 4,688.

## 3. Deterministic 250 m block ids

`block_ix = floor(X_ft / 820.20997375)`, `block_iy = floor(Y_ft /
820.20997375)`, with 820.20997375 ft = 250 m exactly, so `block_id_250m =
"B<ix>_<iy>"` is reproducible for any later run and never depends on the sample.

| diagnostic | value |
|---|---|
| distinct blocks | 6,964 |
| stems per block | median 2, min 1, max 250 |
| panel rows in blocks holding ≥ 2 stems | 90.9 % |
| treated stems per block | median 1 |
| blocks containing at least one treated stem | 2,014 |

This is the clustering key for later two-way standard errors; no model was run
with it here.

## 4. Open items carried into Model 1 / Model 2

1. **Height outcome is thin for the treated arm** — 244 of 5,001 treated rows
   (4.9 %), 14 of them in 2023–2025. Model 1 must either adopt an explicit
   observation rule (nearest measured height at or before each boundary) or run
   on the screened equal-n interval sample, and say which.
2. **Volumetric wave break** — median `dV_it` is negative for both arms in
   2017–2023 (treated −0.62, control −0.16 m³/yr) and for treated in 2007–2012
   (−0.17), consistent with the documented hull re-derivation rather than tree
   loss. Wave effects are required and the hull-product change must be stated.
3. **D_it** is missing for 8,691 rows (16.8 %) and the 2017 level dips
   (matched-pool mean 0.267 m³/m² against 0.457 in 2012 and 0.620 in 2023);
   `D_lag` carries the same gap, so D terms lose the same rows.
4. **SVF** — complete in the full-buffer table (100 % of rows, median 1.000 for
   2002–2023), but 62.4 % of stems have zero within-stem spread across those
   waves and 2025 is a modelled value (median 0.869, flagged). An earlier note
   quoted 81 % coverage; that figure came from the 24-column summary stressor
   table, not from the full-buffer table used here.
5. **Pavement** has no 2002 value by design; in this panel every window start is
   2007 or later, so `Pct_Pavement_it` is 100 % populated, but no 2002-relative
   pavement term can be built.
6. **2023–2025 is a 2 year window with 132 treated rows** and no volumetric
   outcome; report its coefficient as unstable.

Nothing else was written: no JPG, PNG, table or figure was created or modified
outside the two panel files and this note.
