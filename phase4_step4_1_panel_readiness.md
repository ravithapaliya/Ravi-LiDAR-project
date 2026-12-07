# Phase 4 · Sub-step 4.1 — Panel & CEM weight readiness check

Charlotte, NC 2002 tree cohort · EPSG:2264 (1 m = 3.28084 ft; ft → m × 0.3048;
ft² → m² × 0.09290304; ft³ → m³ × 0.0283168) · anchored to
`Charlotte_only_Framework_results\Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp`
and the Step 3.1/3.2 outputs · inside the City of Charlotte boundary.

This note only reports what exists and what is missing before Model 1
(annualized vertical growth) and Model 2 (annualized 3D volumetric growth). No
regression was run, no figure was produced, no column was invented, and no
drive-wide scan was performed: every input below was opened by exact path.

---

## 1. What the matched cohort is

| file | rows | role |
|---|---|---|
| `ravi1\data_tables\step3_2_cem_matched_2025.csv` | 27,553 Tree_IDs | **canonical matched set** behind the 5,001 vs 5,001.0 balance |
| `Charlotte_only_Framework_results\Charlotte_Cohort_CEM_Matched_2025.shp` | 32,865 features | legacy Step 3B CEM (own `CEM_Weight`, `G_0207…G_2325`, `D_build_*`); superseded, not the 5,001/5,001.0 result |
| `ravi1\data_tables\Charlotte_Master_Cohort_Step3B_Matched.csv/.shp` | 33,629 rows, 92 cols | legacy matched master with `CEM_Weight`; keep only as provenance |
| `ravi1\data_tables\step3_1_staggered_cohorts_2025.csv` | 33,488 Tree_IDs | cohort labels, building-cover series, baseline covariates for the treated |

The canonical matched table has 17 columns: `Tree_ID, Group, X_Coord, Y_Coord,
LCZ, LCZ_class, func_group, cohort, matched_cohort, role, weight, H_base_m,
V_base_m3, bldg_base, svf_base, pave_base, n_cohorts`. Rows are unique on
`Tree_ID` (5,001 `role = treated`, 22,552 `role = control`); the controls'
weights sum to 5,001.0, which is the post-CEM pair already published
(max |SMD| = 0.035).

Window composition of that pool:

| matched_cohort | treated | control | panel rows |
|---|---|---|---|
| 2007–2012 | 321 | 7,134 | 7,455 |
| 2012–2017 | 884 | 8,638 | 9,522 |
| 2017–2023 | 3,664 | 6,551 | 10,215 |
| 2023–2025 | 132 | 229 | 361 |
| **total** | **5,001** | **22,552** | **27,553** |

The Phase 4 panel unit is therefore (**Tree_ID, matched_cohort**), 27,553 rows;
`cohort` carries `G_ig` (`never_treated` for controls). `first_treat_interval`
in the Step 3.1 table is entirely empty — use `cohort`, not that column.

## 2. Longitudinal column inventory

| quantity | where it actually lives | coverage |
|---|---|---|
| Heights 2002–2025 | `step2_2_validated_cohort_2025.csv` `H_<year>_m` | 100 / 55 / 46 / 44 / 34 / 75 % |
| Hull volumes 2007–2023 (m³) | same table, `Vol_<year>_m` | 70 / 91 / 80 / 87 % |
| 2025 volume | **none in the curated chain** | — |
| D_it (building volume density, m³/m²) | `Charlotte_Cohort_Dbuild_2002_2025.shp`, `D_build_20` = 2002, `D_build__1…__5` = 2007, 2012, 2017, 2023, 2025 (year mapping verified: `dD_02_07 = D_build__1 − D_build_20`, etc., exact to 1e-6) | 22,862 / 27,553 matched (83.0 %) |
| D_it lag | same shapefile, previous wave | same 83.0 % |
| SVF_it | `step1_3_full_buffer_stressors_2002_2025.csv` `SVF_<year>` (2002–2023 measured, 2025 modelled and offset-calibrated to 2023) | 27,114 / 33,488 (81.0 %) |
| Pct_Pavement_it | same file, `pct_pavement_<year>`, exact 20 m buffer, roofs erased | 100 % for 2007–2025; 2002 absent by design |
| Building cover (what CEM used) | `step3_1_staggered_cohorts_2025.csv` `bldg_cover_<year>`, `bldg_base` | 100 % |
| G_ig | `step3_1_staggered_cohorts_2025.csv` `cohort` | 100 % |
| w_i | `step3_2_cem_matched_2025.csv` `weight` | 100 %, but see G1 |
| spatial cluster id | **absent everywhere** | — |

Two traps in that table are worth stating plainly.

* `step3_1_staggered_cohorts_2025.csv` `H_base_m / V_base_m3 / bldg_base /
  svf_base / pave_base` are filled only for the 5,828 treated; `H_base_m`
  also falls back to the nearest **earlier** flight when the window start is
  missing. It is a matching covariate, not `H_start` of the window, so it
  cannot be used to build `dH_it`.
* `bldg_base` in the CEM strata is building **cover share** (0–1), not D_it
  (m³/m²). D_it was never a matching covariate, so no balance claim about D
  should be made in Phase 4.

## 3. Can dH_it and dV_it be computed?

Both are computable as signed first differences of measured waves, later minus
earlier, divided by the interval length in years, with no `abs()` and no
modulus:

```
dH_it = (H_<end>_m − H_<start>_m) / (end − start)          m/yr
dV_it = (Vol_<end>_m − Vol_<start>_m) / (end − start)      m³/yr
```

`dV_it` uses the convex-hull volumes, whose pooled per-tree fill is the 0.2215
reference (0.2215 × measured height × measured crown area on measured crowns
only); the 0.50 synthetic layer is not used anywhere and no 2025 value is
invented. Availability on the 27,553 matched rows:

| window | treated rows | dH_it treated | dH_it control | dV_it treated | dV_it control |
|---|---|---|---|---|---|
| 2007–2012 | 321 | 11 | 3,003 | 298 | 6,576 |
| 2012–2017 | 884 | 31 | 3,026 | 471 | 7,186 |
| 2017–2023 | 3,664 | 188 | 1,941 | 2,591 | 5,020 |
| 2023–2025 | 132 | 14 | 91 | — | — |
| **total** | **5,001** | **244 (4.9 %)** | **8,061** | **3,360 (67.2 %)** | **18,782** |

So the volumetric outcome is largely present (22,142 rows with `dV_it`) while
the height outcome is present for only 244 of 5,001 treated crowns — the end
wave of a treated window often has no measured height (e.g. `H_2023_m` exists
for 316 of the 3,664 treated in 2017–2023, against 11,218 measured 2023 stems
cohort-wide). That asymmetry, not the CEM weights, is what constrains Model 1.

## 4. Missing inputs and gaps before Model 1 / Model 2

1. **No per-window CEM weight.** `weight` is one value per Tree_ID, summed over
   the matched cohorts a control serves (16,203 of 22,552 controls serve 2–4
   cohorts; `n_cohorts` 1–4). A staggered weighted TWFE needs
   `w_(i,window)`. It is recoverable deterministically by writing the
   per-cohort weights out of `run_cem` in
   `codes\step3_1_2_3_staggered_cem_balance_2025.py` (evidence below), but it
   is **not stored anywhere today**.
2. **Height outcome sparse for the treated arm** (table above): 244 treated
   rows, 4.9 %, and 14 in the 2023–2025 window. Either an observation rule is
   adopted (e.g. nearest measured height at or before each window boundary,
   which changes the estimand and must be documented), or Model 1 is estimated
   on the screened equal-n interval sample
   (`step2_2_screened_panel_2025.csv`: 8,006 interval rows, 6,101 stems, both
   endpoints measured, unweighted and not cohort-specific). Both routes are
   defensible; running Model 1 on the 27,553-row pool as built is not.
3. **No canonical 2025 volume.** `step2_2_validated_cohort_2025.csv` stops at
   `Vol_2023_m`, the hull layer stops at 2023, and
   `audit_2023_2025_lidar_uncertainty.csv` records `Vol_2025_Method` as
   missing ("no independent 2025 3D convex hull layer exists"). The 2023–2025
   volumetric interval must be dropped from Model 2, not filled.
4. **Unit defect in `step1_2_growth_2002_2025.csv`.** Its `Vol_*_m` and
   `dV_*` are exactly 35.3147 × the validated m³ values
   (35.3147 = 1 / 0.0283168, identical on every row), i.e. cubic feet labelled
   as m³, so `dV_*` there is ft³/yr. Its implied fill exceeds 1 (median 2.25 in
   2007, 6.38 in 2023), which no convex hull can. Do not take volumes or `dV`
   from that table; build them from the validated cohort.
5. **2025 heights in that same table are a superseded series.** Its
   `H_2025_m` is 0 % identical to the audited `H_2025_m` for the 16,000 stems
   present in both, and its `dH_2023_2025` has median −1.39 m over 2023→2025
   (stable controls −1.61 m) against the audit's +0.93 m offset on 8,884
   stable controls. Rebuild 2025 heights from the validated cohort; the
   growth-table 2023→2025 height interval is not usable.
6. **D_it missing for 17 % of the matched pool.** 4,691 matched Tree_IDs are
   absent from `Charlotte_Cohort_Dbuild_2002_2025.shp`, so they have no D level
   and no lag. Decide: drop them (and re-report the panel n) or recompute D for
   those buffers. Also the 2017 level breaks the series (mean 0.267 against
   0.457 in 2012 and 0.620 in 2023), so a window fixed effect — or a
   wave-specific check — is needed before D change is interpreted.
7. **SVF_it is nearly time-invariant for most stems.** Median within-stem
   spread across 2002–2025 is 0.0 and 62 % of stems have an identical 2002 and
   2023 value, with 18.9 % missing altogether; 2025 is modelled, not measured.
   Under tree + window fixed effects SVF is identified only off the ~38 % that
   move, and no measured-2025 SVF claim can be made.
8. **Pavement has no 2002 value** (no impervious product, no usable intensity
   that year), so `Pct_Pavement_it` cannot enter a 2002-relative term and the
   first pavement change is 2007→2012. Values 2007–2025 are complete and
   genuinely time-varying (median 0.044 → 0.098). Ignore the identically named
   `pct_pavement_*` columns in `step1_2_growth_2002_2025.csv`: they are a
   single static snapshot repeated for every year.
9. **No spatial cluster id.** Clustering can currently only be on `Tree_ID`;
   `X_Coord / Y_Coord`, `LCZ` and the matching `Stratum` are the only spatial
   handles. A block id (e.g. a 250 m grid cell in EPSG:2264) has to be built
   before two-way clustered standard errors.
10. **Thin window.** 2023–2025 contributes 132 treated rows (145 treated
    before matching), so its window coefficient will be unstable and should be
    reported as such rather than read as a 2023–2025 effect.
11. **No 2002 volumetric baseline.** `Vol_2002_m` is 0 for 32,778 of 33,629
    stems (97.5 %), so `dV_2002_2007` is not a change between two measurements.
    The earliest usable volumetric window is 2007–2012, which matches the Step
    3 cohort set.

## 5. What is ready to assemble (no model run here)

A Phase 4 build can already key on `Tree_ID` + `matched_cohort` and pull:
`cohort` → `G_ig`; `weight` → a control weight to be split per cohort (G1);
`H_<start>_m, H_<end>_m` → `dH_it`; `Vol_<start>_m, Vol_<end>_m` → `dV_it`
(2007–2023 only); `D_build_<year>` and its previous wave → `D_it` and
`D_(i,t−1)`; `SVF_<year>` → `SVF_it`; `pct_pavement_<year>` →
`Pct_Pavement_it` (2007 onward); `LCZ` and `func_group` as time-invariant
controls. Columns and units above are the ones to cite in the Phase 4 methods
text; the six gaps that block a defensible estimate are G1, G2, G3, G4, G5 and
G6.

Nothing was written except this note; no figure, table, PNG or JPG was created
or modified.