# Phase 3 output summary — staggered cohorts and CEM

Run of `codes/step3_1_2_3_staggered_cem_balance_2025.py`.
Anchor: `H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results\Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp`,
inside the City of Charlotte boundary, EPSG:2264 (US survey feet; 1 m = 3.28084 ft,
ft to m ×0.3048, ft² to m² ×0.09290304, ft³ to m³ ×0.0283168).

## Step 3.1 — staggered cohorts (33,488 crowns, all with a complete cover series)

| cohort | treated crowns |
|---|---|
| 2007–2012 | 723 |
| 2012–2017 | 1,060 |
| 2017–2023 | 3,900 |
| 2023–2025 | 145 |
| **treated total** | **5,828** |
| never-treated pool | 24,991 |
| changed, no spike (excluded) | 2,669 |

Each crown carries exactly one cohort label (0 duplicated Tree_IDs, 0 coincident
crown centres). `cover_change_2002_2025` is stored signed (−0.4006 to +1.0000,
5.6 % negative); the stability screen that defines never-treated controls uses a
separate `abs_cover_change_2002_2025` column, so no change metric is stored as a
magnitude.

### 3.1.1 Tree_IDs versus tree-window rows (duplicate audit)

The cohort holds **33,488 unique 2002 `Tree_ID`s** and every table in this
project keeps one row per `Tree_ID`. The matched analysis, however, works on
**tree-window rows**: a treated crown belongs to exactly one window, while a
never-treated crown is re-used as a control in every window it covers. The two
counts are therefore different and are reported separately.

Rebuilt with the same `baseline_at()` the strata use
(`codes\step3_1_2_3_staggered_cem_balance_2025.py`, `window_observation_audit()`):

| window | treated rows | control rows | observation rows | unique Tree_IDs in window |
|---|---|---|---|---|
| 2007–2012 | 723 | 24,991 | 25,714 | 25,714 |
| 2012–2017 | 1,060 | 24,991 | 26,051 | 26,051 |
| 2017–2023 | 3,900 | 24,991 | 28,891 | 28,891 |
| 2023–2025 | 145 | 24,991 | 25,136 | 25,136 |
| **all windows** | **5,828** | **99,964** | **105,792** | **30,819 distinct IDs** |

Verification, asserted in the script and not merely stated here:

* **(Tree_ID, window) pairs are unique: 0 duplicates** (and 0 duplicates of
  `(Tree_ID, window, role)`). Each window’s row count equals its count of unique
  `Tree_ID`s, so no crown can enter a stratum twice and inflate a control count.
* The 5,828 treated rows are 5,828 distinct `Tree_ID`s, one window each — the
  same count as the staggered-cohort table above.
* The 99,964 control rows come from **24,991 distinct never-treated `Tree_ID`s**,
  each appearing up to 4 times (once per window), which is 4.00 windows per
  control on average; the identical per-window control count is the signature of
  a crown that is eligible in all four windows.
* 105,792 observation rows come from **30,819 distinct `Tree_ID`s**, 2,669 fewer
  than the 33,488 cohort because the changed-no-spike crowns are excluded from
  both arms.
* **99,099** of the 99,964 control rows fall inside the plotted 3–35 m bins; the
  remaining 865 sit below 3 m or above 35 m and are the only reason the figure’s
  panel (a) total differs from the audit total.

The audit table is written to
`data_tables\step3_1_window_observations_2025.csv` on every figure rebuild.

## Step 3.2 — coarsening trial (height bin width)

Exact strata per cohort: baseline height, baseline crown volume, baseline
building cover (fixed 4 bins: 0, (0, 0.05], (0.05, 0.15], (0.15, 1]), baseline
SVF, baseline pavement share, LCZ class, functional group.

| height bin | volume bins | site bins | treated retained | retention | strata | strata with both sides | median controls/stratum | max abs SMD after |
|---|---|---|---|---|---|---|---|---|
| **1.0 m** | **5** | **6** | **5,001 / 5,828** | **85.81 %** | **1,436** | **1,259** | **13** | **0.035** |
| 1.5 m | 5 | 6 | 5,048 / 5,828 | 86.62 % | 1,202 | 1,071 | 15 | 0.037 |
| 1.5 m | 4 | 6 | 5,074 / 5,828 | 87.06 % | 1,090 | 984 | 15 | 0.039 |
| 2.0 m | 4 | 6 | 5,080 / 5,828 | 87.17 % | 949 | 845 | 18 | 0.038 |
| 2.0 m | 3 | 6 | 5,100 / 5,828 | 87.51 % | 858 | 771 | 19 | 0.039 |

Rule: the finest height bin that keeps at least 70 % of treated crowns **and**
leaves every |SMD| at or below 0.10. The 1.0 m / quintile configuration is
chosen: widening to 2.0 m / terciles recovers only 99 more treated crowns
(1.7 percentage points) while collapsing 578 strata and coarsening the volume
control.

Bin-width adjustment made this revision: SVF and pavement moved from quartiles
(4 bins) to sextiles (6 bins). With quartiles the largest post-match |SMD| was
0.091 (baseline pavement share); sextiles cut it to 0.035 for 29 fewer treated
crowns (0.5 percentage points of retention).

Per-cohort retention is uneven because the earliest window holds mostly small
crowns with no exact counterpart: 2007–2012 321 of 723 (44.4 %), 2012–2017 884
of 1,060 (83.4 %), 2017–2023 3,664 of 3,900 (93.9 %), 2023–2025 132 of 145
(91.0 %).

## Figure 3.1 — height bins, bin width and staggered windows

`figures_rse\step3_1_height_bins_coarsening_2025.jpg`, 300 DPI JPG, RGB,
4506 × 1959 px. Separate from the balance figure: it documents the binning
decision itself, not the post-weighting balance, and carries no sky-view-factor
or LCZ layer — those covariates appear only in the Step 3.3 balance figure.

* **Panel (a) — the distribution across height classes.** 32 one-metre bins from
  3–4 m to 34–35 m on a log tree-window axis (not a count of trees). Orange: the
  5,828 treated `Tree_ID`s, one window each, binned at their own cohort's
  baseline year. Blue: 99,964 control-window rows from the 24,991 never-treated
  `Tree_ID`s, each crown entering every window it covers; 99,099 of those rows
  fall inside the plotted 3–35 m range. In total 105,792 observation rows from
  30,819 distinct `Tree_ID`s, with 0 duplicate `(Tree_ID, window)` pairs.
  **No numbers sit on the bars.** Sixty-four counts (32 bins × two series) could
  not be printed without collisions or without landing inside the taller partner
  bar, so the panel names only the two peaks — 1,564 treated in the 5–6 m bin,
  22,368 control rows in the 4–5 m bin — and every bin's exact treated and
  control counts, with their percentages, are written to
  `data_tables\step3_1_height_bin_counts_2025.csv`. The shape is read from the
  bars, the values from the table.
* **Panel (b) — bin width and the coarsening trial.** The five trials of the
  table above. Each tick is labelled with the height-bin width and the number of
  baseline-volume quantiles (5, 5, 4, 4, 3); the site quantiles were held at
  sextiles in every trial and are described in §3.2 rather than plotted, so the
  axis stays a height-bin and volume-quantile axis. Bars read on the left axis,
  treated crowns retained (%); the line with diamond markers reads on the right
  axis, the largest post-weighting |SMD|. Both axes are coloured and labelled
  with their series, the 0.10 SMD threshold is written on the line, and the
  number of strata is printed inside each bar. Widening the bin and dropping
  volume quantiles raises retention from 85.8 % to 87.5 % (99 more treated
  crowns), keeps every |SMD| between 0.035 and 0.039 — inside the 0.10 rule —
  but cuts the strata from 1,436 to 858. The 1.0 m / quintile configuration is
  highlighted.
* **Panel (c) — retention by window.** Matched treated crowns over treated crowns
  for each staggered window: 321 of 723 (44 %), 884 of 1,060 (83 %), 3,664 of
  3,900 (94 %), 132 of 145 (91 %); the pale remainder is the part of each window
  that finds no control in its exact stratum.

**Bins are described here, not contrasted.** Panel (a) shows where the cohort's
crowns stand by baseline height; it sets no Control against Treated. The
same-`Tree_ID` contrast across bins and intervals is estimated in the Phase 3 CEM
balance figure (`step3_3_cem_love_plot_weighted_2025.jpg`, treated 5,001 against
weighted control 5,001, +0.0 %) and in the equal-n closed trajectory panel
(`step2_1_lcz_trajectories_2025.jpg`). After CEM weighting the arms are 5,001
treated against 5,001.0 effective control (+0.0 %, every |SMD| ≤ 0.10, largest
0.035) — the comparison the study reads and the only pair the balance figure
contrasts, far closer than, say, 1,000 vs 2,000, where the gap equals the whole
smaller arm. The unadjusted 5,828 vs 24,991 pool is recorded in §3.3, not in the
figure. No count in panel (a) should be read as a group contrast.

## Step 3.3 — weighted balance (7 covariates)

| covariate | SMD before | SMD after |
|---|---|---|
| Initial height | −0.145 | +0.002 |
| Initial crown volume | −0.144 | −0.006 |
| Baseline building cover (20 m) | +0.041 | −0.025 |
| Baseline sky view factor | −0.042 | −0.018 |
| Baseline pavement share | +0.326 | +0.035 |
| LCZ class | −0.157 | −0.000 |
| Functional group | −0.085 | +0.000 |

**Counts, and what they mean.** The balance figure contrasts only the weighted
pair; the unadjusted pool is recorded here, not plotted.

| stage | treated | control | difference |
|---|---|---|---|
| Unadjusted pre-matching pool (starting material, not a compared pair) | 5,828 | 24,991 never-treated | 4.29 : 1 |
| **Post-CEM weighted contrast (what the figure shows)** | **5,001** | **5,001.0 effective control** | **+0.0 %** |

The weighted control side is built from 22,552 control units whose CEM weights
sum to the treated count. All seven |SMD| are at or below 0.10 after weighting,
the largest 0.035 (baseline pavement share, 0.326 before).

**Crowns versus rows.** The 5,828 treated are 5,828 unique 2002 `Tree_ID`s, each
in exactly one staggered window. The 24,991 controls are unique `Tree_ID`s as
well, but the matched analysis runs on tree-window rows: a never-treated crown is
reused as a control in every window it covers, so the same 24,991 `Tree_ID`s give
99,964 control rows (4.00 rows per crown). A control's weight belongs to its
(`Tree_ID`, window) row, so the 5,001.0 weighted control total is a sum of row
weights rather than a count of trees.

Volume is 0.2215 × measured height × measured crown area on measured crowns
only; implied crown areas from the stored volumes have median 3.2 m² (2007),
9.3 m² (2012), 10.8 m² (2017), 8.4 m² (2023), consistent with the measured
crowns. No 0.50 synthetic layer and no 2025 volume is used.

## Outputs

* `figures_rse\step3_3_cem_love_plot_weighted_2025.jpg` — 300 DPI JPG, 2294 × 1642 px; legend and caption carry only the weighted pair (5,001 vs 5,001.0, +0.0 %, max |SMD| 0.035), with the unadjusted pool documented in §3.3 rather than in the figure.
* `figures_rse\step3_1_height_bins_coarsening_2025.jpg` — 300 DPI JPG, 4506 × 1959 px.
* `data_tables\step3_1_height_bin_counts_2025.csv` (32 one-metre bins: treated `Tree_ID`s, control-window rows, and each series' share of its binned total — the exact values behind panel (a))
* `data_tables\step3_1_staggered_cohorts_2025.csv` (33,488 × 29)
* `data_tables\step3_2_cem_matched_2025.csv` (27,553 rows; 5,001 treated, 22,552 control units, weights summing to 5,001)
* `data_tables\step3_1_window_observations_2025.csv` (per-window treated / control / observation row counts, unique `Tree_ID`s, duplicate check — the section 3.1.1 audit)
* `data_tables\step3_2_cem_strata_counts_2025.csv` (per-cohort treated/control counts by height bin and volume quantile)
* `data_tables\step3_2_cem_coarsening_2025.csv` (the trial table above)
* `data_tables\step3_3_cem_balance_2025.csv` (SMDs, counts, and the coarsening used)
* `data_tables\step4_did_results_2025.csv` (re-estimated on the refreshed matched set)
