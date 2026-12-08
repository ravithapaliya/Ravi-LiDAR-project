# Ravi-LiDAR-project

Longitudinal analysis of a young-tree cohort in Charlotte, North Carolina, followed
through six LiDAR acquisitions between 2002 and 2025 (2002, 2007, 2012, 2017, 2023,
2025). The question is whether new building construction inside a tree's root zone
changes how much its crown grows in height and in three-dimensional volume.

Everything needed to read or re-run the analysis is here: the scripts, the tables
they write, the 300 dpi figures, and a markdown log for every Phase 4 sub-step. No
value in the tables or figures is typed by hand; each one is printed by the script
named beside it.

---

## Repository contents

| Path | Contents |
| --- | --- |
| `codes/` | 16 analysis scripts, in run order, Phases 1–4 |
| `data_tables/` | 26 canonical CSV tables, one set per pipeline stage |
| `figures_rse/` | 12 canonical 300 dpi JPEG figures |
| `*.md` (root) | Phase 4 logs and Phase 2/3 documentation |

---

## Study design

- **Cohort.** Crown polygons mapped from the 2002 LiDAR canopy surface, kept when
  top height is 3.1–6.0 m, reduced to one point at each crown centroid and given a
  permanent `Tree_ID`. The cohort is 33,488 trees inside the Charlotte boundary.
  The identifier is fixed in 2002 and never reissued, so every later measurement
  is joined to the same stem rather than to a re-detected crown.
- **Root zone.** A circle of radius 20 m around each centroid, area
  π·20² = 1,256.64 m². Buildings are that year's published footprints; pavement is
  `union(impervious) − union(that year's buildings)` clipped to the same circle, so
  a roof is never counted twice as both building and pavement.
- **Two group definitions, used for different purposes.**
  1. *Density split* (descriptive comparison, Phases 1–2): Treated when the maximum
     absolute change in building density across the flight intervals exceeds
     0.010 m³/m²; see **Threshold selection** below.
  2. *Staggered event* (causal model, Phases 3–4): Treated in the first interval in
     which new building cover appears in the circle and persists to 2025. Cohort
     sizes: 2007–2012 = 723, 2012–2017 = 1,060, 2017–2023 = 3,900, 2023–2025 = 145,
     for 5,828 treated trees; 24,991 trees never qualify. Trees that changed without
     reaching the event rule (2,669) are kept as a separate group and used neither as
     treated nor as controls, because a change without a construction spike is more
     likely footprint re-mapping than building.
- **Units and projection.** EPSG:2264 (US survey feet) for geometry; 1 m = 3.28084 ft,
  ft → m × 0.3048, ft² → m² × 0.09290304, ft³ → m³ × 0.0283168. Heights are stored in
  metres, volumes in cubic metres, areas in square metres.

---

## Data sources

All layers are the official releases of the agency that holds the record, not
third-party derivatives.

| Layer | Years | Source | Detail |
| --- | --- | --- | --- |
| LiDAR point clouds | 2002, 2007, 2012, 2017, 2023 | Mecklenburg County GIS | Classified per ASPRS (2 = ground, 3–5 = vegetation, 6 = buildings) |
| LiDAR point clouds | 2025 | Mecklenburg County / City of Charlotte collection | 2,478 LAZ tiles, 244 GB |
| Canopy height models, 1 m | all six years | Derived here from the county point clouds | Canopy-only, buildings removed, 2 m minimum |
| Building footprints | 2002, 2007, 2012, 2017, 2023, 2025 | Mecklenburg County GIS | Parcel-linked, with `created_date` and as-built attributes |
| Impervious surfaces | 2007–2025 | Mecklenburg County GIS | Commercial, single-family and right-of-way polygons, with buildings removed before the pavement step |
| Local climate zones | current | WUDAPT 100 m lattice (NLCD v1.0 base) | Used as a categorical control, not as a grouping variable for inference |
| Street-tree functional groups | current | City of Charlotte street-tree inventory, matched to genus/species | Species → functional group, used as a categorical control |
| Administrative boundary | current | City of Charlotte | Clip for the cohort |
| Stream buffer | current | Mecklenburg County hydrography | 150 m exclusion around waterways |
| Transit corridor | current | Charlotte Area Transit System LYNX alignment | 100 m exclusion around the line |
| Canopy checks | all years | Derived from the 1 m canopy height models | Overstory suppression test (crown below 65 % of the 20 m neighbourhood top in ≥ 2 measured years) |

Why official sources matter here:

- One record-keeping agency across six epochs means the same projection, the same
  attribution conventions and the same processing chain, which is what makes a
  height difference between 2007 and 2025 interpretable as a change in the tree.
- County footprints carry administrative creation dates and parcel identifiers, so
  construction timing comes from the cadastral record rather than being inferred
  from imagery.
- Every layer can be re-downloaded and re-checked by a reviewer. A commercial or
  volunteered footprint layer would confound building timing with that layer's
  update cycle, which is exactly the effect being measured.

---

## Pipeline

| Phase | Script | Writes |
| --- | --- | --- |
| 1.1 | `step1_1_anchor_cohort_and_figs_2025.py` | `step1_1_cohort_2002_2025.csv` |
| 1.1b | `step1_1_clean_and_harmonize_cohort_2025.py` | `Charlotte_Cohort_2002_2025_Harmonized.csv` |
| 1.2 | `step1_2_growth_tracking_and_figs_2025.py` | `step1_2_growth_2002_2025.csv` |
| 1.2b | `step1_2_growth_trends_and_figs_2025.py` | `step1_2_full_cohort_trends_2025.csv`, `step1_2_crown_volume_reference_2025.csv` + 2 figures |
| 1.3 | `step1_3_buffer_stressors_2007_2025.py` | `step1_3_full_buffer_stressors_2002_2025.csv` + sky view factor figure |
| 1.3b | `step1_3_pavement_trajectory_2007_2025.py` | `step1_3_pavement_series_2025.csv`, `step1_3_pavement_trajectory_summary_2025.csv` + trajectory figure |
| 1.3c | `step1_3_pavement_fix_figs_2025.py` | pavement validation figure (aerial and LiDAR panels) |
| 2.1–2.2 | `step2_1_2_lcz_species_anomaly_2025.py` | `step2_1_lcz_species_2025.csv`, `step2_1_lcz_trajectory_panel_2025.csv`, `step2_2_validated_cohort_2025.csv`, `step2_2_anomaly_retention_2025.csv` + 4 figures |
| 3.1–3.3 | `step3_1_2_3_staggered_cem_balance_2025.py` | `step3_1_staggered_cohorts_2025.csv`, `step3_1_height_bin_counts_2025.csv`, `step3_1_window_observations_2025.csv`, `step3_2_cem_matched_2025.csv`, `step3_3_cem_balance_2025.csv` + balance figure |
| 4.0 | `step4_0_build_panel_ready_2025.py` | `step4_1_panel_ready_2025.csv`, `step4_1_panel_weights_window_2025.csv` |
| 4.2 | `step4_2_model1_dh_2025.py` | `phase4_model1_dH_estimates.csv` (full-pool Model 1 fits) |
| 4.3 | `step4_3_model2_dv_2025.py` | `phase4_model2_dV_estimates.csv` (full-pool Model 2 fits) |
| 4.4 | `step4_4_model2_buffer_cohort_check_2025.py` | `phase4_step4_5_buffer_cohort_check.md` (log only) |
| 4.5 | `step4_5_tree_id_audit_2025.py` | `phase4_step4_6_tree_id_audit.md` (log only) |
| 4.6 | `step4_7_balanced_models_2025.py` | `step4_model1_dh_estimates_2025.csv`, `step4_model2_dv_estimates_2025.csv`, `step4_balanced_estimation_sample_2025.csv` |
| 4.7 | `step4_6_phase4_summary_figure_2025.py` | `figures_rse/step4_1_phase4_models_summary_2025.jpg` |

Each stage reads only the table written by the previous stage. Steps are numbered by
execution order, not by filename: **4.6** estimates on the balanced samples with
`step4_7_balanced_models_2025.py`, then **4.7** draws the summary figure with
`step4_6_phase4_summary_figure_2025.py`, which reads the two estimate tables that 4.6
wrote and recomputes nothing. The scripts' own docstrings still carry the older
sub-step labels (4.3, 4.4, 4.5, 4.6, 4.8) and the file names are unchanged, because
the tables, logs and figures are already published under them. The Phase 4 markdown
logs sit at the repository root (`phase4_step4_1_panel_readiness.md` …
`phase4_step4_6_tree_id_audit.md`, plus `phase4_models_summary_2025.md`).

---

## Phase 4 estimation design

The panel is one row per tree per matched window. A treated stem contributes exactly
one window (its own cohort); a control can be matched into up to four windows, so
27,553 unique 2002 `Tree_ID`s produce 51,822 observation rows. `(Tree_ID, window)` is
unique throughout, which a dedicated audit confirms for the panel, the weight table,
both estimation samples and every cohort-window subset.

- **Outcomes.** `dH_it = (H_end − H_start) / years` in m/yr and
  `dV_it = (Vol_end − Vol_start) / years` in m³/yr; both signed, later minus earlier,
  with no absolute value or modulus anywhere.
- **Model 1** (height) covers 2007–2012, 2012–2017, 2017–2023 and 2023–2025.
  **Model 2** (volume) covers 2007–2012, 2012–2017 and 2017–2023 only: the 2023–2025
  window is excluded because no 2025 volume is measured, and no 2002 volumetric
  baseline is created.
- **Volumes** are the measured 3-D convex-hull volumes of `step2_2_validated_cohort_2025.csv`
  (heights 2007–2023), whose pooled per-tree fill is the 0.2215 reference
  (0.2215 × measured height × measured crown area on measured crowns). The 0.50
  synthetic layer is never used and no volume is imputed.
- **Specification.** `y_it = b0 + b1 Treated + b2 D_it + b3 (Treated × D_it) + b4 D_(i,t−1)
  + b5 SVF_it + b6 pavement share + window FE + LCZ FE + functional-group FE + e_it`,
  fitted by WLS with the per-window CEM weight, standard errors clustered on the
  deterministic 250 m block id (`block_id_250m`, 6,964 blocks in the panel).
- **No `Tree_ID` fixed effect.** Each treated stem contributes one window, so a stem
  effect would absorb the treated indicator and its interaction with density; the
  estimate is a matched cross-section with window, LCZ and functional-group controls,
  and the logs say so rather than implying within-stem identification.
- **Balanced arms.** The full matched pool leaves 192 treated against 13,982 control
  rows (73 : 1) in Model 1 and 2,592 against 28,646 (11 : 1) in Model 2. Controls are
  therefore sub-sampled inside each window at 1.25 per treated row, by probability
  proportional to the CEM weight and a fixed seed, and re-weighted so each window's
  control total equals its treated count: 1.25–1.26 : 1 unweighted and 1.00 : 1
  weighted. The treated arm is untouched; controls are dropped, never synthesised.
- **SVF.** `SVF_it` is the window-end value; for 2023–2025 it is the modelled 2025
  value and the panel flags it as modelled rather than measured.

---

## Integrity rules enforced

- All stems anchor to exact 2002 `Tree_ID`s; zero duplicate `(Tree_ID, window)`
  pairs, confirmed in `phase4_step4_6_tree_id_audit.md`.
- Growth is signed, later minus earlier; no `abs()` or modulus on any change metric.
- The 0.2215 fill applies to measured crowns only; never the 0.50 synthetic layer.
- No 2023–2025 volume, no 2025 volume and no 2002 volumetric baseline are created.
- The cubic-foot-as-cubic-metre columns of `step1_2_growth_2002_2025.csv`
  (`Vol_2002_m` … `Vol_2023_m`, which are ft³ values under an m suffix) are excluded
  from the published table, together with the superseded 2025 height and static
  pavement columns that table carried; Phase 4 volumes come from
  `step2_2_validated_cohort_2025.csv` instead.
- The 2025 sky view factor stays flagged as modelled, not measured.
- Standard errors are clustered on 250 m spatial blocks in Phase 4.
- Group sizes are kept comparable where contrasted: the balanced arms sit at
  1.25–1.26 : 1, not 11 : 1 or 73 : 1.

---

## Results

Balanced-arm weighted regressions with 250 m block-clustered standard errors
(`step4_model1_dh_estimates_2025.csv`, `step4_model2_dv_estimates_2025.csv`):

| Model | Outcome | Rows / stems | Treated vs control rows | Treated × D | SE | p | 95 % CI |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | dH_it, m/yr | 434 / 433 | 192 vs 242 (1.26 : 1) | +0.0393 | 0.0981 | 0.689 | −0.1529 to +0.2315 |
| 2 | dV_it, m³/yr, 2007–2023 | 5,833 / 5,713 | 2,592 vs 3,241 (1.25 : 1) | +0.0788 | 0.1130 | 0.485 | −0.1426 to +0.3002 |

- Treated main effects: Model 1 −0.3689 m/yr (SE 0.1772, p = 0.037); Model 2
  −2.2155 m³/yr (SE 0.2050, p < 0.001).
- R² 0.108 (Model 1) and 0.117 (Model 2); minimum detectable interaction at 80 %
  power 0.275 m/yr and 0.316 m³/yr per m³/m². Both interactions sit below their
  minimum detectable effect and both intervals include zero, so the sign is the
  result and the magnitude is not.
- Full-pool fits on the same specification, before balancing, are in
  `phase4_model1_dH_estimates.csv` (+0.1090 m/yr, SE 0.0655, p = 0.096) and
  `phase4_model2_dV_estimates.csv` (+0.1380 m³/yr, SE 0.0910, p = 0.129), with their
  robustness variants (unweighted, density trimmed at the 99th percentile, 2017–2023
  dropped). They are reported for transparency, not as the headline: their arms are
  73 : 1 and 11 : 1, which is why the balanced tables are the ones cited.

**Matching.** 5,828 treated trees enter the staggered design; the CEM retains them
across height bins, volume quintiles and site-density quartiles with functional group
and local climate zone balanced exactly. Standardized mean differences before and
after matching are in `step3_3_cem_balance_2025.csv` and the balance figure.

---

## Threshold selection

Every cut below is either derived from the data, forced by measurement precision, or
chosen to be conservative. None was taken from a textbook default.

### 1. Building-density cut: 0.010 m³/m²

**What the number is.** Building density is footprint volume per unit area of the
root zone:

    D = Σ(footprint area × building height) / 1,256.64 m²      [m³/m²]

and the grouping variable is the largest absolute change between consecutive flight
years, `dD`. A tree is Treated when `dD > 0.010 m³/m²`. Density rather than footprint
share was chosen because a driveway and a two-storey house cover the same ground but
do not shade the same crown; density keeps the vertical dimension of the disturbance.

**The cut sits in an empty part of the distribution.** Across the 33,613 trees with a
finite `dD`, 71.3 % are below 0.002 m³/m², 27.3 % are above 0.012 m³/m², and only
1.3 % fall between 0.005 and 0.02. The distribution is two-peaked with a wide valley,
so any cut placed between about 0.005 and 0.020 reclassifies roughly one tree in a
hundred. The split is therefore a property of the trees, not of the decimal chosen.

**The cut survives a full sweep.** Candidate values 0.0, 0.005, 0.01, 0.02, 0.05, 0.1
and 0.2 were evaluated:

| Cut (m³/m²) | Treated | Control | Ambiguous | Ambiguous share |
| --- | --- | --- | --- | --- |
| 0.005 | 9,319 | 24,180 | 130 | 0.39 % |
| **0.010** | **9,130** | **24,358** | **125** | **0.37 %** |
| 0.020 | 8,905 | 24,607 | 101 | 0.30 % |
| 0.050 | 8,491 | 24,924 | 198 | 0.59 % |
| 0.100 | 7,451 | 25,821 | 341 | 1.01 % |
| 0.200 | 4,733 | 28,462 | 418 | 1.24 % |

0.010 keeps the largest treated group at the smallest ambiguous share of any usable
cut. It also does not cost balance: summed |SMD| over baseline height and baseline
density is 1.4046 at 0.010 against 1.3993 at 0.100 — a difference of 0.0053, or 0.4 %
of the measure — while 0.050 is worse at 1.4270. Raising the cut to 0.05 discards 639
treated trees and buys nothing.

**The cut is physically small.** 0.010 m³/m² across the 1,256.64 m² circle is 12.6 m³
of new building volume in the root zone — a shed or a small addition, not a
demolition.

**The cut is conservative.** Setting it low classifies more trees as exposed, which
can only dilute the estimated effect. It cannot manufacture one. For a study whose
claim is that construction reduced growth, that asymmetry is the right direction to
err in.

### 2. Supporting thresholds

| Choice | Value | Reason |
| --- | --- | --- |
| Starting height | 3.1–6.0 m | Below ~3 m, LiDAR crowns merge with shrubs and vehicles and the height error exceeds the growth being measured; above ~6 m growth has saturated and change reflects pruning, removal or storm damage. One life stage keeps a metre of growth comparable across all trees. |
| Root-zone radius | 20 m | Crown radius plus rooting spread; 10 m misses the driveway and street, 30 m charges a tree for a neighbour's building. |
| Hull validity | V/(H·A) in 0.05–1.00 | Rejects hulls that are physically impossible for their own crown cylinder. |
| Treatment event | Δcover ≥ 0.02, ≥ 25 % relative gain where baseline cover ≥ 5 %, end cover ≥ 10 %, persists to 2025 | 2 percentage points ≈ 25 m², larger than year-to-year resampling error; the persistence rule stops a cleared and rebuilt lot counting twice. |
| Static control | total change < 0.02 | Surroundings must not move at all for a tree to be an unexposed control. |
| Stream buffer | 150 m | Removes riparian corridors, where management is driven by waterway rules rather than the parcel. |
| Transit corridor | 100 m | Removes the LYNX line, where clearing follows the alignment rather than the lot. |
| Overstory suppression | crown below 65 % of the 20 m neighbourhood top in ≥ 2 measured years | Suppressed crowns grow partly in shade, so their height change is not comparable. |
| CEM bins | height 1 m, volume quintiles, site-density quartiles; ≥ 70 % treated retention | Coarsest bins that still hold balance; widened only if retention falls. |
| Spatial blocks | 250 m grid | Deterministic block id for clustered standard errors; no analysis groups by any other administrative geography. |

### 3. Why the sources are official

The threshold work above is only meaningful if the underlying layers are consistent
across epochs, so the study uses county LiDAR and county building and impervious
records throughout. A single agency, a single projection and a single classification
convention remove the possibility that a "construction effect" is really a change of
data vendor between years. Where a derived layer was unavoidable — canopy height
models, hull volumes, sky view factor, local climate zones — the derivation is a
script in `codes/`, so the transformation is inspectable rather than assumed.

---

## File inventory

### Tables (`data_tables/`, 26 CSV)

| Phase | Table | Role |
| --- | --- | --- |
| 1 | `step1_1_cohort_2002_2025.csv` | 2002 cohort, 33,629 rows |
| 1 | `Charlotte_Cohort_2002_2025_Harmonized.csv` | cleaned units + per-interval `dD_*` |
| 1 | `step1_2_growth_2002_2025.csv` | height panel for every tree × flight year |
| 1 | `step1_2_full_cohort_trends_2025.csv` | interval growth by group |
| 1 | `step1_2_crown_volume_reference_2025.csv` | reference volumes |
| 1 | `step1_2_threshold_selection_2025.csv`, `step1_2_threshold_verification_2025.csv` | 3.1–6.0 m and 0.010 m³/m² evidence |
| 1 | `step1_3_full_buffer_stressors_2002_2025.csv` | per tree per year: building cover, building density, sky view factor, pavement |
| 1 | `step1_3_pavement_series_2025.csv`, `step1_3_pavement_trajectory_summary_2025.csv` | pavement components after spike repair |
| 2 | `step2_1_lcz_species_2025.csv` | local climate zone, species, functional group |
| 2 | `step2_1_lcz_trajectory_panel_2025.csv` | closed-panel trajectories by LCZ class |
| 2 | `step2_2_validated_cohort_2025.csv` | cohort after the spatial anomaly tests, with measured heights and 3-D hull volumes |
| 2 | `step2_2_anomaly_retention_2025.csv` | retention by anomaly test |
| 3 | `step3_1_staggered_cohorts_2025.csv` | cohort labels |
| 3 | `step3_1_height_bin_counts_2025.csv`, `step3_1_window_observations_2025.csv` | coarsening and window cells |
| 3 | `step3_2_cem_matched_2025.csv` | matched sample with CEM weights |
| 3 | `step3_3_cem_balance_2025.csv` | covariate balance before and after matching |
| 4 | `step4_1_panel_ready_2025.csv` | 51,822 `(Tree_ID, window)` rows over 27,553 stems |
| 4 | `step4_1_panel_weights_window_2025.csv` | per-window CEM weights (`Tree_ID`, `window`, `role`, `w_it`): 51,822 rows, one per panel row, summing per window to the stored stem weight |
| 4 | `step4_model1_dh_estimates_2025.csv`, `step4_model2_dv_estimates_2025.csv` | balanced Model 1 / Model 2 coefficients (canonical) |
| 4 | `step4_balanced_estimation_sample_2025.csv` | the exact rows and weights behind the balanced fits |
| 4 | `phase4_model1_dH_estimates.csv`, `phase4_model2_dV_estimates.csv` | full-pool fits and robustness variants |

### Figures (`figures_rse/`, 12 JPG, 300 dpi)

| Figure | Phase | Content |
| --- | --- | --- |
| `step1_2_annualized_growth_boxplots_2025.jpg` | 1 | annualized height growth by group and interval |
| `step1_2_absolute_change_2023_2025.jpg` | 1 | absolute change, 2023–2025 |
| `step1_3_svf_trajectory_2002_2025.jpg` | 1 | sky view factor trajectory |
| `step1_3_pavement_trajectory_2007_2025.jpg` | 1 | pavement trajectory by group; the non-building pavement surface follows its own resurfacing and maintenance schedule, so this figure is descriptive and is not the building-infill treatment |
| `step1_3_pavement_validation_2025.jpg` | 1 | pavement validation against aerials and LiDAR |
| `step2_1_lcz_distribution_2025.jpg` | 2 | LCZ composition of the cohort |
| `step2_1_lcz_trajectories_2025.jpg` | 2 | growth trajectories by LCZ class |
| `step2_1_species_functional_groups_2025.jpg` | 2 | species and functional-group composition |
| `step2_2_anomaly_filtering_2025.jpg` | 2 | effect of each anomaly screen |
| `step3_1_height_bins_coarsening_2025.jpg` | 3 | height-bin coarsening |
| `step3_3_cem_love_plot_weighted_2025.jpg` | 3 | weighted covariate balance |
| `step4_1_phase4_models_summary_2025.jpg` | 4 | Model 1 and Model 2 coefficients with 250 m block-clustered intervals |

### Documentation (root)

`phase4_models_summary_2025.md` (balanced-arm models, exact counts and filenames),
`phase4_step4_1_panel_readiness.md` (panel columns and gaps),
`phase4_step4_2_panel_assembly.md` (panel construction),
`phase4_step4_3_model1_dH.md` and `phase4_step4_4_model2_dV.md` (full-pool fits),
`phase4_step4_5_buffer_cohort_check.md` (cohort-window sensitivity),
`phase4_step4_6_tree_id_audit.md` (`Tree_ID` uniqueness audit),
`step2_1_species_functional_groups_documentation.md` (species assignment),
`step3_cem_output_summary_2025.md` (cohorts, matching, balance).

---

## Step-by-step pipeline

All sixteen scripts run from the repository root (`python codes/<script>`) in the
order below, and each step reads only tables written by earlier steps. The raw
layers — LiDAR tiles, orthophotography, municipal impervious polygons, county
footprint releases, the WUDAPT LCZ raster, the Charlotte boundary,
`Creeks_Streams.shp` and `LYNX_Blue_Line_Route.shp` — are named by exact
absolute path inside the scripts and are never located by scanning a drive; they
are not stored here. Every table and figure the scripts write is committed.
EPSG:2264 is US survey feet, so conversions are applied at the point of use
(1 m = 3.28084 ft, m = ft × 0.3048, m² = ft² × 0.09290304,
m³ = ft³ × 0.0283168), and every growth rate is later minus earlier with no
`abs()` on any growth metric.

### Step 1.1a — anchor the 2002 cohort · `codes/step1_1_anchor_cohort_and_figs_2025.py`

- **Inputs** the best available cohort table in `ravi1/data_tables/`
  (`Charlotte_Cohort_2002_2025_Fixed.csv`, else `..._Clean.csv`, else
  `Charlotte_Master_Cohort_Step3B_Matched.csv`), which are the tabular export of
  `Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp`, the 2002 cohort clipped
  to `Charlotte_NC_Boundary.shp`. No raster and no shapefile is re-read here.
- **Operations** deduplicate on `Tree_ID`; coerce the six `H_<year>_m` and
  `Vol_<year>_m` waves to numeric; turn an exact `0.0` in any post-2002 height or
  volume column into `NaN` so a missed detection cannot draw a zero dip; rebuild
  `max_abs_dD` and `max_dD` from the `dD_*` footprint-change columns; assign
  Control where `max_abs_dD ≤ 0.050` and Treated where `max_dD > 0.050`
  (the 0.050 data-driven threshold, see *Threshold selection*).
- **Outputs** `data_tables/step1_1_cohort_2002_2025.csv`. The two step-1.1
  trajectory JPGs this script writes were superseded by the step-1.2 figure set
  and are not retained.

### Step 1.1b — harmonise heights and volumes · `codes/step1_1_clean_and_harmonize_cohort_2025.py`

- **Inputs** `Charlotte_Cohort_2002_2025_Fixed.csv`, falling back to the step-1.1a
  table.
- **Operations** the same `0.0 → NaN` rule; a 2023-versus-2025 unit check against
  the measured waves; recomputed `dH_2023_2025` and `dV_2023_2025` with
  1st–99th-percentile trimming of the annualised rates; re-applied 0.050
  threshold. The 2025 volume is **not** synthesised: the old block that replaced
  `V_2025` with `Vol_2023 × (1 + 0.03 × 2/6) + clip(H_2025 − H_2023) × 2.5` is
  commented out and deliberately left visible as the rejected method.
- **Outputs** `data_tables/Charlotte_Cohort_2002_2025_Harmonized.csv`, the table
  every later step reads.
- **Caution** the figure-cleanup block at the top of this script deletes every
  `*.jpg` in `figures_rse/` before it starts. That block predates the JPG-only
  policy; skip it (or comment the `os.remove` loop) when re-running, or the twelve
  canonical figures are lost.

### Step 1.2a — the growth table · `codes/step1_2_growth_tracking_and_figs_2025.py`

- **Inputs** the step-1.1 cohort table, the 2025 QOL summary
  `QOL_NPA_Canopy_Summary_Min2m_ExtendedMetrics_2025.csv` and the 2025 CHM.
- **Operations** annualised height and volume change over 2002–2007, 2007–2012,
  2012–2017, 2017–2023 and 2023–2025 from consecutive measured waves only;
  `0.0` treated as missing; a 2025 unit check so no artificial spike enters.
- **Outputs** `data_tables/step1_2_growth_2002_2025.csv`, retained with the tile
  identifier column and the five `Vol_*_m` columns removed. Its `H_*` and `dH_*`
  columns are used downstream; its `Vol_*_m` / `dV_*` columns are cubic feet
  labelled m³ (exactly 35.3147 × the m³ values) and are used nowhere in this
  study.

### Step 1.2b — fixed-cohort volumetric trends and the two Phase 1 figures · `codes/step1_2_growth_trends_and_figs_2025.py`

- **Inputs** the Harmonized table; `Charlotte_Master_Cohort_Step2_LCZ_Cleaned.shp`
  for crown geometry; `Charlotte_Master_Cohort_ConvexHull_Vols.shp` for the
  measured 3-D hull volumes (2007–2023); the 2025 QOL summary; the 2025 CHM tile
  list for the height cross-check.
- **Operations** a closed longitudinal cohort — a stem enters only with a measured
  height in all six flights and a measured crown polygon in 2007, 2012, 2017 and
  2023, so no stem is swapped between intervals; a stem leaves one interval only
  if it loses more than 1.0 m of height **and** more than 30 % of crown area
  there; volume = 0.2215 × measured height × measured crown area on measured
  crowns, the 0.50 synthetic layer never read and no 2025 volume invented; 2025
  heights checked against the QOL summary and the clean 2025 CHM with no offset;
  1:1 caliper matching on log 2002 height and log 2002 crown area at 0.50 pooled
  SD (seed 42) for the equal-n panels; signed change everywhere.
- **Outputs** `data_tables/step1_2_full_cohort_trends_2025.csv`,
  `data_tables/step1_2_crown_volume_reference_2025.csv`,
  `figures_rse/step1_2_annualized_growth_boxplots_2025.jpg`,
  `figures_rse/step1_2_absolute_change_2023_2025.jpg`.

### Step 1.3a — the 20 m buffer stressor table · `codes/step1_3_buffer_stressors_2007_2025.py`

- **Inputs** the Harmonized table; `Charlotte_NC_Boundary.shp`; the six CHMs
  (`Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_<year>.tif`, and
  `Meck_CHM2023.tif`); `Mecklenburg_BHM_2025_1m.tif`; the five municipal
  impervious products; the six `Charlotte_Buildings_<year>.shp` releases; the
  per-flight LiDAR tiles; `Charlotte_Cohort_SVF_2002_2025.shp`; and the
  impervious-surface metadata text probe. The `ByNPA` token inside the countywide
  CHM file names, and the `QOL_NPA_Canopy_Summary...` file name read by step 1.2a,
  are parts of those released product names only: no administrative subdivision is
  read, matched, stratified or reported anywhere in this pipeline.
- **Operations** an exact 20 m circle around each stem centre
  (65.6168 ft radius, 1,256.64 m² analytically, 1,254.62 m² as polygonised);
  non-building pavement = that year's impervious polygons unioned inside the
  buffer **minus that year's building footprints**, so a roof is never counted as
  pavement; because the 2007 and 2012 products ship no right-of-way or apron
  class, ground returns (ASPRS class 2) are used to measure bright, non-building
  ground and the LiDAR share is calibrated on the complete 2017, 2023 and 2025
  vectors before it is applied to the two incomplete years, recovering the
  missing road, sidewalk and apron paving (raw vector share and LiDAR-fused share
  both stored); per-tree 16-bin intensity histograms (16 intensity units per bin)
  test the paving signal under the canopy; 2002 has no impervious product, no
  imagery and no usable intensity (0 of 52 tiles), so `pct_pavement_2002` stays
  `NaN` rather than receiving a placeholder; `bldg_cover_<year>` is footprint
  share of the buffer, `D_build_<year>` is building volume density (m³/m²) from
  the Dbuild layer, and `SVF_<year>` is measured for 2002–2023 and **modelled for
  2025** from the 2025 canopy and building surfaces, offset-calibrated to the
  measured 2023 values and flagged as modelled.
- **Outputs** `data_tables/step1_3_full_buffer_stressors_2002_2025.csv` and
  `figures_rse/step1_3_svf_trajectory_2002_2025.jpg`. The script also writes an
  impervious-metadata probe table; that diagnostic is not retained in the
  repository.
- **Note** no administrative subdivision is used as a grouping variable anywhere;
  every stem in the cohort is carried, nothing is dropped at this stage.

### Step 1.3b — non-building pavement trajectory · `codes/step1_3_pavement_trajectory_2007_2025.py`

- **Inputs** `Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp`; the Harmonized
  table; the five parcel impervious classes (Non-Single-Family/Commercial and
  Single-Family for each year); the right-of-way/apron classes (measured, never
  plotted); the five footprint layers.
- **Operations** every share is that year's municipal impervious polygons
  intersected with the 20 m circle, divided by the circle area; the plotted basis
  is the parcel pair present in all five products, while the road class —
  31.7 and 34.2 sq mi of long thin corridors, 0.046 and 0.050 of a buffer, absent
  in 2007 and 2012 — is measured and stored but excluded from both series so no
  step comes from a product change; one fixed building mask, the union of all five
  footprint layers, is erased from every year, because Control buffers hold 0.1 %
  building cover in the 2017 layer against 3.0 % in 2023 and a per-year mask would
  move the series without any paving happening; groups from `dD_*` (Control
  ≤ 0.010, Treated > 0.010 in any interval); Control drops only stems whose buffer
  gains more than 0.05 footprint cover between 2017 and 2023, and every Treated
  stem is paired 1:1 with a Control on log 2002 height and log 2002 crown area at
  a 0.50 pooled-SD caliper without replacement; signed arithmetic throughout, no
  `abs()`, no imputation, and no stem dropped for having no pavement in a year.
- **Outputs** `data_tables/step1_3_pavement_series_2025.csv`,
  `data_tables/step1_3_pavement_trajectory_summary_2025.csv`,
  `figures_rse/step1_3_pavement_trajectory_2007_2025.jpg`.
- **Interpretation** this surface follows its own resurfacing and maintenance
  schedule, so the trajectory is descriptive and is not the building-infill
  treatment.

### Step 1.3c — pavement validation panels · `codes/step1_3_pavement_fix_figs_2025.py`

- **Inputs** three cohort stems with their 20 m buffers; 2007 MrSID aerial
  photography; 2025 winter orthophotography; that year's impervious polygons and
  footprints; the raw LiDAR returns over each buffer.
- **Operations** draws each buffer over both dates with that year's impervious
  minus that year's buildings shaded, the buffer circle, and the returns coloured
  by height above local ground, so a reader can check that the vector pavement
  matches the surface and the returns; the MrSID imagery is read through the QGIS
  `gdal_translate` because the Python GDAL build here ships without the MrSID
  driver.
- **Outputs** `figures_rse/step1_3_pavement_validation_2025.jpg`.
- **Note** the trajectory figure and its two tables are written by step 1.3b, not
  here.

### Step 2.1–2.2 — LCZ, four functional groups, anomaly screens · `codes/step2_1_2_lcz_species_anomaly_2025.py`

- **Inputs** `step1_3_full_buffer_stressors_2002_2025.csv`; the Harmonized table;
  the WUDAPT raster `CONUS_LCZ_map_NLCD_v1.0_epsg4326.tif` (100 m lattice); the
  street-tree inventory shapefile; `Creeks_Streams.shp`;
  `LYNX_Blue_Line_Route.shp`; the boundary; the six CHM rasters.
- **Operations** LCZ is sampled at the stem from the WUDAPT raster reprojected to
  EPSG:2264, and a stem outside the raster keeps `NaN` instead of being given a
  default class; species are assigned by explicit binomial rules first, then a
  genus table, then a common-name fallback, with the join limited to the crown's
  own radius (3.05–12.2 m) and forced one-to-one so no street tree labels two
  crowns; the four accepted groups are 1 large long-lived hardwoods, 2
  fast-growing shorter-lived hardwoods, 3 conifers and 4 understory/ornamentals,
  with unmatched records left at 0 and model-assigned groups flagged as such; the
  anomaly screens run in order — outside 150 m of a stream, outside 100 m of the
  LYNX Blue Line, then canopy position, where a crown must reach 0.65 of the local
  canopy top in at least two measured years and in at least half of them, using
  the CHM neighbourhood as the top; every screen is tallied by arm; the LCZ
  trajectory panel is a closed longitudinal sample restricted to LCZ 6 and 11 at
  equal n, compared within stem, with any interval pair whose signed change falls
  below −1.0 m dropped where it occurs.
- **Outputs** `data_tables/step2_1_lcz_species_2025.csv`,
  `data_tables/step2_1_lcz_trajectory_panel_2025.csv`,
  `data_tables/step2_2_validated_cohort_2025.csv`,
  `data_tables/step2_2_anomaly_retention_2025.csv`,
  `figures_rse/step2_1_lcz_distribution_2025.jpg`,
  `figures_rse/step2_1_lcz_trajectories_2025.jpg`,
  `figures_rse/step2_1_species_functional_groups_2025.jpg`,
  `figures_rse/step2_2_anomaly_filtering_2025.jpg`. Two intermediate panels this
  script also writes (functional-group and screened panels) are diagnostic and
  not retained.
- **Note** the Chave-style height–volume relation used for crowns without a hull
  is fitted here by ordinary least squares on measured crowns and reported in
  `step2_1_species_functional_groups_documentation.md`; nothing is imputed into
  the measured series.

### Step 3.1–3.3 — staggered cohorts, CEM, weighted balance · `codes/step3_1_2_3_staggered_cem_balance_2025.py`

- **Inputs** `step2_2_validated_cohort_2025.csv` and
  `step1_3_full_buffer_stressors_2002_2025.csv`.
- **Operations, Step 3.1** treatment is the first window (2007–2012, 2012–2017,
  2017–2023, 2023–2025) in which the 20 m buffer gains building cover of at least
  0.02 (≈ 25 m²), with a relative gain of at least 0.25 when the start cover is at
  least 0.05 (otherwise an end cover of at least 0.10) and the gain still present
  in 2025 (`cover_2025 ≥ cover_start + 0.5 Δ`); never-treated controls change by
  less than 0.02 in absolute value in every window; `changed_no_spike` and
  `unknown` stems belong to neither arm. **Step 3.2** baseline covariates are read
  at each cohort's start year (initial height, initial 3-D volume, building cover,
  SVF, pavement share, LCZ, functional group); height is binned at 1.0 m and
  baseline volume in quintiles, with 1.5 m, 2.0 m, quartile and tercile trials
  written to the coarsening table; SVF and pavement are stratified in sextiles
  because quartiles left a residual pavement SMD of 0.091 against 0.052 for
  sextiles at 29 fewer treated crowns; the chosen coarsening is the finest that
  keeps at least 70 % of treated stems with every |SMD| at or below 0.10; controls
  are weighted `n_treated / n_control` inside each exact stratum, and a control
  serving several cohorts keeps one row with its weights summed so `Tree_ID` stays
  unique. **Step 3.3** standardised mean differences are computed unweighted
  before matching and CEM-weighted after.
- **Outputs** `data_tables/step3_1_staggered_cohorts_2025.csv`,
  `data_tables/step3_1_height_bin_counts_2025.csv`,
  `data_tables/step3_1_window_observations_2025.csv`,
  `data_tables/step3_2_cem_matched_2025.csv`,
  `data_tables/step3_3_cem_balance_2025.csv`,
  `figures_rse/step3_1_height_bins_coarsening_2025.jpg`,
  `figures_rse/step3_3_cem_love_plot_weighted_2025.jpg`.
- **Result** 5,001 treated stems against 5,001.0 CEM-weighted controls, the balance
  the Phase 4 weights are built from.

### Step 4.0 — panel assembly, per-window weights, 250 m blocks · `codes/step4_0_build_panel_ready_2025.py`

- **Inputs** `Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp` and
  `Charlotte_Cohort_Dbuild_2002_2025.shp` (fields `D_build_20`, `D_build__1` …
  `D_build__5`, `dD_*`); `step3_1_staggered_cohorts_2025.csv`,
  `step3_2_cem_matched_2025.csv`, `step3_3_cem_balance_2025.csv`,
  `step2_2_validated_cohort_2025.csv`, `step1_3_full_buffer_stressors_2002_2025.csv`.
- **Operations** the unit is `(Tree_ID, window)`: a treated stem appears once, in
  its own cohort window, and a control appears in the windows it was matched to;
  per-window weights `w_(i,window)` are rebuilt by importing step 3.2's own
  `build_cohorts` and `run_cem` with the published coarsening, so they are the
  same object behind the 5,001 versus 5,001.0 balance rather than a re-derivation;
  covariates are attached at the window start; outcomes are signed first
  differences of measured waves only (`dH_it`, `dV_it`, with `dV` defined for
  2007–2012, 2012–2017 and 2017–2023 only); `D_it`, `D_lag`, `SVF_it` and pavement
  at both ends are attached; the 250 m block id is `floor(coord_ft /
  820.20997375)` with 820.20997375 ft = 250 m, deterministic and stable across
  runs; the script refuses `step1_2_growth_2002_2025.csv` volume columns (cubic
  feet labelled m³), the superseded 2025 height series and the static pavement
  snapshot, and it creates no 2002 volumetric baseline and no 2025 volume.
- **Outputs** `data_tables/step4_1_panel_ready_2025.csv` (51,822 rows over 27,553
  stems) and `data_tables/step4_1_panel_weights_window_2025.csv` (51,822 rows,
  one per panel row, per-window weights summing to the stem weight).

### Step 4.2 — Model 1, vertical growth · `codes/step4_2_model1_dh_2025.py`

- **Inputs** the panel and the per-window weight table.
- **Operations** `dH_it = b0 + b1 Treated_i + b2 D_it + b3 (Treated_i × D_it) +
  b4 D_(i,t-1) + b5 SVF_it + b6 Pct_Pavement_it + window FE + LCZ FE +
  functional-group FE + e_it`, estimated by WLS with `w_(i,window)`, standard
  errors clustered on the deterministic 250 m block id; no `Tree_ID` fixed effect,
  because each treated stem contributes exactly one window and a stem effect would
  absorb the treated indicator and its interaction; robustness variants
  (unweighted, `D` winsorised at the 99th percentile, 2017–2023 dropped) are
  written alongside the headline fit.
- **Outputs** `data_tables/phase4_model1_dH_estimates.csv` and the log
  `phase4_step4_3_model1_dH.md`. Full-pool interaction +0.1090 m/yr per m³/m²
  (SE 0.0655, p = 0.096) on 73 : 1 arms, reported for transparency and not the
  headline.

### Step 4.3 — Model 2, volumetric growth · `codes/step4_3_model2_dv_2025.py`

- **Inputs** the panel and the per-window weight table, with `dV_it` taken from
  the validated cohort's measured hull volumes.
- **Operations** the same specification with `dV_it` as the outcome
  (`dH` → `dV`, 2007–2023 windows only), WLS with the per-window CEM weight,
  window/LCZ/functional-group fixed effects and 250 m block-clustered standard
  errors; the 2023–2025 window is excluded by construction and asserted absent;
  the same robustness set is written.
- **Outputs** `data_tables/phase4_model2_dV_estimates.csv` and the log
  `phase4_step4_4_model2_dV.md`. Full-pool interaction +0.1380 m³/yr per m³/m²
  (SE 0.0910, p = 0.129) on 11 : 1 arms.

### Step 4.4 — 50 m availability check and cohort-window sensitivity · `codes/step4_4_model2_buffer_cohort_check_2025.py`

- **Inputs** the panel, the Model 2 estimates and the Dbuild layer's attribute
  table.
- **Operations** establishes by exact-path inspection that the framework carries
  one building-volume-density product, on exact 20 m buffers (`Buf_Area_m` =
  1,254.62 m² at every stem, a 0.16 % polygon-vertex difference from π·20² =
  1,256.64 m²), and no 50 m counterpart; scaling the 20 m density by (50/20)² is
  refused as fabrication because it assumes uniform density across the annulus;
  then restates the 20 m result and reports treated/control counts, weighted
  control totals, arm medians and block-clustered differences in means for each
  cohort window, plus one interaction per window.
- **Outputs** `phase4_step4_5_buffer_cohort_check.md` (no table, no figure).

### Step 4.5 — Tree_ID uniqueness audit · `codes/step4_5_tree_id_audit_2025.py`

- **Inputs** the panel, the weight table, the CEM-matched table, the staggered
  cohort table and the validated cohort.
- **Operations** checks, for the panel, the weights, both estimation samples and
  every cohort-window subset, that `(Tree_ID, window)` pairs are unique, that a
  treated stem appears once and never as a control, that a control appears at most
  once per window and at most four times overall, that every `Tree_ID` is an exact
  2002 anchor id, that the covariate merges add no rows, and that every growth
  metric equals the signed first difference rebuilt from the raw waves.
- **Outputs** `phase4_step4_6_tree_id_audit.md`; the audited facts are 27,553
  matched stem ids (5,001 treated, 22,552 control), 51,822 rows, zero duplicate
  pairs.

### Step 4.6 — balanced arms and canonical estimates · `codes/step4_7_balanced_models_2025.py`

- **Inputs** the panel and the per-window weight table.
- **Operations** the full pool leaves 73 : 1 and 11 : 1 control-to-treated, so the
  control pool is sub-sampled **inside each window** at 1.25 control rows per
  treated row, by probability proportional to the existing per-window CEM weight
  (the controls the design already favours), with seed `20251207`; the treated arm
  is untouched — every treated stem carrying the outcome stays; the kept controls
  are then re-weighted so that, in each window, Σw_control = n_treated, giving
  1.25–1.26 : 1 unweighted and 1.00 : 1 weighted; both models are refitted on the
  balanced samples with the same specification, fixed effects and 250 m
  block-clustered errors; the minimum detectable effect is computed at 80 % power
  for each interaction.
- **Outputs** `data_tables/step4_model1_dh_estimates_2025.csv` and
  `data_tables/step4_model2_dv_estimates_2025.csv` (the canonical coefficient
  tables), `data_tables/step4_balanced_estimation_sample_2025.csv` (the exact rows
  and weights), and `phase4_models_summary_2025.md`. Model 1: 434 rows over 433
  stems, 192 treated against 242 control rows, 358 blocks, interaction +0.0393
  (SE 0.0981, p = 0.689, 95 % CI −0.1529 to +0.2315), treated main effect −0.3689,
  R² 0.1080, MDE 0.275. Model 2: 5,833 rows over 5,713 stems, 2,592 treated
  against 3,241 control rows, 2,825 blocks, interaction +0.0788 (SE 0.1130,
  p = 0.485, CI −0.1426 to +0.3002), treated main effect −2.2155, R² 0.1170,
  MDE 0.316; weighted sums are exactly 192/192 and 2,592/2,592.

### Step 4.7 — canonical Phase 4 summary figure · `codes/step4_6_phase4_summary_figure_2025.py`

- **Inputs** `step4_model1_dh_estimates_2025.csv` and
  `step4_model2_dv_estimates_2025.csv`, read directly.
- **Operations** a two-panel forest plot of the balanced fits: Model 1 in deep blue
  (`#1F4E79`) and Model 2 in warm orange (`#C55A11`), with the stored 250 m
  block-clustered 95 % intervals; no regression is re-run and no value is
  recomputed here. The canvas is 4380 × 2520 px at 300 dpi, RGB, white background,
  with margins checked for clipped labels.
- **Outputs** `figures_rse/step4_1_phase4_models_summary_2025.jpg`, the only
  canonical Phase 4 figure. **Step 4.6 must run before this step**: the figure reads
  `data_tables/step4_model1_dh_estimates_2025.csv` and
  `data_tables/step4_model2_dv_estimates_2025.csv`, the balanced estimates written
  by `codes/step4_7_balanced_models_2025.py`, and recomputes nothing from the panel.

A complete run leaves 26 CSVs in `data_tables/`, ten markdown logs at the
repository root and 12 figures in `figures_rse/`, every figure a 300 dpi JPG with
no PNG copy and no numbered variant.

---

## Known limitations

- **Matched cohort size and structure.** 27,553 unique 2002 `Tree_ID`s are matched:
  5,001 treated and 22,552 never-treated control stems, giving 51,822 panel rows. Each
  treated stem contributes exactly one row, in its own cohort window; each control
  contributes one to four rows. `(Tree_ID, window)` is unique everywhere — 0 duplicate
  pairs in the panel, in the per-window weight table, in both estimation samples and
  in every cohort-window subset.
- **Signed growth only.** `dH_it` and `dV_it` are later minus earlier, divided by the
  interval length; no absolute value or modulus is applied to any change metric, and
  4,258 negative dH rows and 18,113 negative dV rows are retained rather than folded.
- **Volumes.** The 0.2215 fill factor is applied to measured crowns only and never to
  the 0.50 synthetic layer. The 2023–2025 volumetric window is excluded because no
  2025 volume is measured, no 2025 volume and no 2002 volumetric baseline are created,
  and the five cubic-foot-as-cubic-metre `Vol_*_m` columns of
  `step1_2_growth_2002_2025.csv` are not used.
- **No 50 m building density.** One building-volume-density product exists and it is
  built on exact 20 m buffers (`Buf_Area_m` = 1,254.62 m² at every stem, a 0.16 %
  polygon-vertex difference from π·20² = 1,256.64 m²); no 50 m buffer or 50 m
  density layer exists in the framework, so a 50 m versus 20 m contrast cannot be
  estimated and was not approximated by rescaling the 20 m values.
- **Sparse treated height rows.** Model 1 rests on 192 treated rows in the balanced
  sample (9, 24, 149 and 10 by window), against 242 control rows; Model 2 rests on
  2,592 treated rows against 3,241. The treated arm therefore identifies the height
  interaction from very few independent crowns.
- **Power and minimum detectable effects.** With 250 m spatial block-clustered
  standard errors (358 blocks in Model 1, 2,825 in Model 2), the interaction
  estimates are +0.0393 m/yr per m³/m² (SE 0.0981, p = 0.689) and
  +0.0788 m³/yr per m³/m² (SE 0.1130, p = 0.485). Their minimum detectable effects at
  80 % power are 0.275 m/yr and 0.316 m³/yr — roughly seven and four times the point
  estimates — and both 95 % intervals include zero. The signs are the result; the
  magnitudes are not resolved by this sample.
- **Full-pool fits are reported, not headlined.** The unbalanced samples are 73 : 1
  and 11 : 1 control to treated, which is why the balanced 1.25 : 1 (unweighted) and
  1.00 : 1 (weighted) tables are the ones cited; the full-pool coefficients remain in
  `phase4_model1_dH_estimates.csv` and `phase4_model2_dV_estimates.csv` for
  transparency.
- **Modelled 2025 sky view factor.** In the 2023–2025 window, `SVF_it` is modelled and
  is flagged as modelled in the panel; every other window uses measured values.
- **No `Tree_ID` fixed effect.** Each treated stem contributes one window, so a stem
  effect would absorb the treated indicator and its interaction; the estimates are
  matched cross-sections with window, LCZ and functional-group controls, not
  within-stem changes.
- **Missing density records and the 2017 dip.** `D_it` is absent for part of the
  matched pool, so the estimation samples are the subset with a building-density
  record; the 2017 density level dips against 2012 and 2023, which window effects
  absorb but do not explain.
- **Negative volumetric medians in 2017–2023.** Both arms show negative median dV in
  that window, which is the documented hull re-derivation rather than measured tree
  loss; window effects absorb the common part, and that window is reported separately
  in the robustness block.
- **Non-building pavement is descriptive.** The pavement surface follows its own
  resurfacing and maintenance schedule, so `step1_3_pavement_trajectory_2007_2025.jpg`
  documents a correlated but separate process and is not the building-infill
  treatment.
