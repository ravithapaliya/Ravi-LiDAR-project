# Phase 4 · Sub-step 4.6 — Tree_ID uniqueness and non-duplication audit

Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to `Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp` and `step4_1_panel_ready_2025.csv` · City of Charlotte boundary. This sub-step audits structure only: no regression is re-estimated and no figure is produced.

## 1. Duplicate (Tree_ID, window) pairs and stem counts

| dataset | rows | unique Tree_IDs | duplicate (Tree_ID, window) pairs | max rows per stem | max rows per (stem, window) |
|---|---|---|---|---|---|
| panel (step4_1_panel_ready_2025.csv) | 51,822 | 27,553 | **0** | 4 | 1 |
| weights (step4_1_panel_weights_window_2025.csv) | 51,822 | 27,553 | **0** | 4 | 1 |
| Model 1 sample (dH_it) | 14,174 | 8,547 | **0** | 4 | 1 |
| Model 2 sample (dV_it, 2007–2023) | 31,238 | 18,506 | **0** | 3 | 1 |

Anchor: 83,875 exact 2002 Tree_IDs in the intersect layer; the panel uses 27,553 of them, and no panel, Model 1 or Model 2 row carries a Tree_ID outside it (panel 0, Model 1 0, Model 2 0 outside).

## 2. Treated and control structure

| dataset | treated rows | treated stems | control rows | control stems | rows per treated stem | rows per control stem |
|---|---|---|---|---|---|---|
| panel (step4_1_panel_ready_2025.csv) | 5,001 | 5,001 | 46,821 | 22,552 | 1.00 | 2.08 |
| weights (step4_1_panel_weights_window_2025.csv) | 5,001 | 5,001 | 46,821 | 22,552 | 1.00 | 2.08 |
| Model 1 sample (dH_it) | 192 | 192 | 13,982 | 8,355 | 1.00 | 1.67 |
| Model 2 sample (dV_it, 2007–2023) | 2,592 | 2,592 | 28,646 | 15,914 | 1.00 | 1.80 |

- Treated stems in the panel: 5,001 rows for 5,001 stems, so exactly one row each; 5,001 of 5,001 sit in their own cohort window (`cohort == window`), 0 outside.
- Treated stems that also appear as controls: 0.
- Control rows whose Tree_ID is also a treated stem: 0.
- Control window counts: {1: 6349, 2: 9314, 3: 5712, 4: 1177} (max 4), and no control repeats a window (0 duplicates).
- The published matched table has 27,553 rows / 27,553 stems with 0 duplicate Tree_IDs, and the panel covers exactly its 27,553 stems (set difference 0).

## 3. Cohort-window subsets

| window | treated rows | control rows | rows | stems | duplicate pairs |
|---|---|---|---|---|---|
| panel 2007-2012 | 321 | 7,134 | 7,455 | 7,455 | 0 |
| panel 2012-2017 | 884 | 13,608 | 14,492 | 14,492 | 0 |
| panel 2017-2023 | 3,664 | 21,523 | 25,187 | 25,187 | 0 |
| panel 2023-2025 | 132 | 4,556 | 4,688 | 4,688 | 0 |
| Model 2 2007-2012 | 259 | 5,495 | 5,754 | 5,754 | 0 |
| Model 2 2012-2017 | 361 | 9,400 | 9,761 | 9,761 | 0 |
| Model 2 2017-2023 | 1,972 | 13,751 | 15,723 | 15,723 | 0 |
| Model 1 2007-2012 | 9 | 2,549 | 2,558 | 2,558 | 0 |
| Model 1 2012-2017 | 24 | 4,352 | 4,376 | 4,376 | 0 |
| Model 1 2017-2023 | 149 | 5,477 | 5,626 | 5,626 | 0 |
| Model 1 2023-2025 | 10 | 1,604 | 1,614 | 1,614 | 0 |

## 4. Join inflation

- Panel rows before covariate merges 51,822; after the one-to-one Tree_ID merges 51,822 (+0), so no join multiplied a row.
- Per-window membership sums to 51,822 rows, equal to the panel (True), and the panel/weight merge on (Tree_ID, window) returned 51,822 rows — the full panel, with no unmatched weight row.
- Stems with 1 / 2 / 3 / 4 panel rows: {1: 11350, 2: 9314, 3: 5712, 4: 1177}. The 1-row group is 11,350 stems = 5,001 treated + 6,349 controls matched into a single window; the remaining controls carry 2–4 rows, never two in the same window.

## 5. Signed growth reconstruction

- `dH_it` rebuilt as (H_end − H_start)/years matches the panel on 16,536 rows: max |difference| 1.78e-15.
- `dV_it` rebuilt as (Vol_end − Vol_start)/years matches on 37,811 rows: max |difference| 3.55e-15.
- Sign preservation: `dH_it < 0` on 4,258 rows and `dV_it < 0` on 18,113 rows. corr(raw height change, dH_it) = 0.8906 and corr(raw volume change, dV_it) = 0.9962, below 1 only because each row is divided by its own interval length; a sign flip or abs() would drive these negative. The exact rebuild (differences at 10⁻¹⁵) is the definitive check: no abs() or modulus reached either outcome.
- `dV_it` is empty for every 2023–2025 row (0 non-missing), and the panel carries no 2025 volume, no 2002 volume and no synthetic 0.50 column: the only volume fields are `Vol_start_m3` and `Vol_end_m3`, drawn from the measured hull years 2007–2023.
- 0.2215 fill provenance is unchanged: volumes are the measured 3-D hull volumes, whose pooled per-tree fill is the 0.2215 reference; no formula volume on an unmeasured crown exists in the panel.

## 6. Reconciliation in one line

27,553 unique 2002 Tree_IDs produce 51,822 panel rows (1.88 rows per stem: 5,001 treated stems at exactly one row each plus 22,552 control stems at 1–4 rows), 14,174 Model 1 rows from 8,547 stems, and 31,238 Model 2 rows from 18,506 stems, with zero duplicate (Tree_ID, window) pairs anywhere and no row added by any merge.

Group sizes behind every contrast stay close where the design contrasts them: the CEM-weighted control totals run 0.92 : 1, 1.59 : 1 and 1.10 : 1 of the treated counts by window, against raw pools of 7–26 : 1 that are never read as group comparisons. No count in this audit is a 6.25× or other area-scaled quantity; nothing was imputed.

No figure was produced in this sub-step.
