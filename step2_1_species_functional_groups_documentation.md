# Step 2.1 — Species functional groups, Charlotte, NC cohort

Documentation for the canonical figure
`H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\step2_1_species_functional_groups_2025.jpg`
(300 DPI JPG, no PNG copies, no `_2` / `_3` / `_4` variants).

Study frame: NAD83 / North Carolina, **EPSG:2264**, whose linear unit is the
**US survey foot**. An axis-aligned coordinate difference in this frame is
already in feet; a coordinate difference read as if it were metres is 3.28084×
too small. Conversions used throughout:

| from | to | multiply by |
|---|---|---|
| metre | foot | 3.28084 |
| foot | metre | 0.3048 |
| square foot | square metre | 0.09290304 |
| cubic foot | cubic metre | 0.0283168 |

Everything below is inside the City of Charlotte boundary. The cohort is
anchored to `H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results\Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp`
(83,875 points, EPSG:2264); no tree enters the analysis that is not identified by
one of its `Tree_ID` values.

---

## 1. Data sources

| input | path | what it contributes |
|---|---|---|
| 2002 master cohort (anchor) | `Charlotte_only_Framework_results\Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp` | the `Tree_ID` list, crown centre (`X_Coord`, `Y_Coord`), 2002 crown `area_sqm`, `height_m`, circularity |
| harmonised heights | `ravi1\data_tables\Charlotte_Cohort_2002_2025_Harmonized.csv` | `H_2002_m` … `H_2025_m`, `Vol_2007_m` … `Vol_2023_m` |
| municipal tree inventory | `Charlotte_only_Framework_data\pgcloud_Charlotte\613dcd9e_155c_48f9_a252_b7dff77f3aeb\613dcd9e_155c_48f9_a252_b7dff77f3aeb.shp` | 199,552 street-tree records with `PrimaryID`, `LatinName`, `CommonName`, `DBH` |
| boundary | `Charlotte_NC\Charlotte_NC_Boundary.shp` | inclusion test (`shapely.contains` on every crown centre) |
| WUDAPT LCZ | `WUDAPT_portal\CONUS_LCZ_map_NLCD_v1.0_epsg4326.tif` | neighbouring panels only; not used in this figure |
| measured 2025 crowns | `ravi1\data_tables\step2_1_2025_crown_volume_measured.csv` | measured crown area (`area_sqm_2025_measured`), used only as a model feature |

Two data tables are produced or refreshed:

* `ravi1\data_tables\step2_1_lcz_species_2025.csv` — one row per crown, with the
  species columns (`genus`, `LatinName`, `CommonName`, `func_group`,
  `match_dist_ft`, `match_source`, `match_primary_id`, `match_dbh_in`).
* `ravi1\data_tables\step2_1_funcgroup_panel_2025.csv` — the four plotted group
  statistics (counts, mean, median, SE, panel years, equal-n check, unlabelled
  comparison).
* `ravi1\data_tables\step2_1_funcgroup_model_2025.csv` — every cross-validated
  metric, the threshold, the coverage at that threshold and the per-group
  inventory / model-assigned counts of section 4.

Cohort construction: 33,488 crowns survive the boundary test and de-duplication
(one row per `Tree_ID`, no two crown centres within 0.5 ft). `Tree_ID` is never
reassigned, so every longitudinal pair in this figure is the same stem.

---

## 2. Spatial join to the municipal inventory

### 2.1 Criteria actually applied

The inventory is stored in EPSG:3857 and is reprojected to EPSG:2264 on read, so
the join works in US survey feet.

1. **Near radius, 20 ft.** Any inventory stem within 20 ft of a crown centre is a
   candidate.
2. **Far radius, 40 ft, only when unambiguous.** A stem between 20 ft and 40 ft is
   accepted only if the *second* nearest stem is at least 1.5× farther than the
   nearest (`d2 ≥ 1.5 · d1`). A crown with two near-equal candidates is left
   unassigned.
3. **One-to-one.** Candidates are processed in ascending distance and a stem can
   label only one crown, so a single street tree cannot name several crowns.
4. **Allometric plausibility gate.** A pair is rejected when the inventory stem is
   under 4 in DBH but the crown already measures 8 m (26.2 ft) or more, or when a
   recorded stem of 24 in DBH or more sits under a crown of 6 m (19.7 ft) or less.
   A recorded sapling cannot be the tall crown standing over it.
5. **Species resolution.** A matched record must resolve through the rules in
   section 3 to one of the four groups; a matched genus outside those groups
   stays in group 0.

### 2.2 Unit correction (this revision)

The earlier version of the join wrote `near = 20 * 0.3048` and `far = 40 * 0.3048`
— a metre-to-foot conversion applied inside a CRS that is already in feet. The
effective radii were therefore 6.1 ft and 12.2 ft, which matched **304** crowns,
while the figure caption claimed a 20 ft / 40 ft rule. Distances stored in
`match_dist_ft` were also divided by 0.3048 and so were 3.28084× too large.

The corrected join uses the radii in frame units (`20.0`, `40.0`) and stores
`d1` directly in feet. Result on the same 33,488 crowns:

| stage | count |
|---|---|
| crowns with a candidate within 20 ft, or an unambiguous 20–40 ft stem | 793 |
| pairs rejected by the allometric gate | 41 |
| crowns matched to an inventory stem | 752 (2.25 %) |
| matched crowns resolving to groups 1–4 | **736** (2.20 %) |
| matched crowns resolving to a genus outside the four groups | 16 |
| crowns left unlabelled (group 0) | 32,752 (97.80 %) |

Matched distance after correction: median 13.4 ft, 95th percentile 33.6 ft,
minimum 0.4 ft (a stem recorded on the crown centre).

Reported before/after for the whole cohort: 304 labelled (0.91 %) → **736
labelled (2.20 %)**, a 2.42× expansion. Group composition widens in the same
proportion: 71 / 86 / 28 / 119 → **197 / 215 / 61 / 263**.

No additional municipal tree layer exists in
`H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_data` (`find -maxdepth 3 -iname "*.shp"`
returns only the pgcloud inventory, the boundary, the streams and the LYNX line),
so the 199,552 records above are the complete municipal source available.

### 2.3 Allometrically plausible spatial matches that were tested and rejected

A stem can stand anywhere inside the crown it produced, so a fixed radius
rejects stems of large crowns. A crown-size-scaled rule was tested: accept a
stem inside `max(20 ft, √(area/π))` when exactly one inventory record falls
there. The 2002 crown areas are small (median 10 m², equivalent radius 5.9 ft;
95th percentile 36 m², 9.6 ft) and the rule recovered **0** crowns beyond the
fixed 20/40 ft rule, because the binding constraint is how far the crowns sit
from any street tree, not the shape of the radius. The rule was not adopted.

---

## 3. Species → functional group rules

Applied in this order, first hit wins; the taxonomy is fixed in
`step2_1_2_lcz_species_anomaly_2025.py` (`BINOMIAL_RULES`, `GENUS_GROUP`,
`COMMON_GENUS`).

1. **Binomial rules** — separate cultivars of a genus that contains both large
   and small trees (e.g. *Acer palmatum* → 4, *Acer rubrum* → 2,
   *Acer platanoides* → 1, *Magnolia grandiflora* → 1, *Magnolia stellata* → 4,
   *Quercus phellos* → 1, *Prunus serotina* → 2).
2. **Genus table** — four groups:
   * 1 Large hardwoods (long-lived shade genera: *Quercus*, *Ulmus*, *Tilia*,
     *Platanus*, *Carya*, *Fagus*, *Fraxinus*, *Nyssa*, *Liriodendron*, …)
   * 2 Fast-growing, shorter-lived hardwoods (*Acer* spp. other than the
     binomial rules, *Liquidambar*, *Populus*, *Salix*, *Gleditsia*, *Melia*,
     *Ailanthus*, *Prunus*, *Pyrus*, *Betula*, …)
   * 3 Conifers (*Pinus*, *Juniperus*, *Cupressus*, *Thuja*, *Chamaecyparis*,
     *Cryptomeria*, *Cedrus*, *Picea*, *Taxodium*, *Metasequoia*, …)
   * 4 Understory and ornamental small trees (*Cornus*, *Lagerstroemia*,
     *Cercis*, *Ilex*, *Amelanchier*, *Magnolia* cultivars, *Buxus*, …)
3. **Common-name fallback** for records with a blank Latin name (e.g. "oak" →
   *Quercus*, "crape"/"crepe" → *Lagerstroemia*).
4. **Group 0 otherwise.** An unmatched crown is never given a default group.

Match-source counts of the 33,488 crowns: `latin_genus` 549, `latin_binomial` 165,
`common_name` 22 (736 in total), `unmatched` 32,752. Of those 32,752, sixteen did
match a stem but resolve to a genus outside the four groups, so the `match_source`
field calls them unmatched while `match_primary_id` is present; the true number of
matched crowns is therefore 752.

---

## 4. Model-assisted functional-group assignment

The 736 inventory-labelled crowns are the only crowns with a measured species
label. Dr. Chen's suggestion was to use them as a training set and let a model
assign a functional group to crowns the inventory cannot name, so that those
crowns are not simply left blank. That is what this section implements, and what
panel (a) of the figure shows.

The model is deployed the way it is trained: **every predictor must exist for an
unlabelled crown**. Inventory `DBH` is therefore excluded — it exists only for
the 736 labelled trees, so a model that used it could not score the crowns it is
meant to label.

### 4.1 Training sample

All 736 labelled crowns with at least one flight height: 197 / 215 / 61 / 263.
No crown is dropped for a missing predictor; missing values inside the predictor
matrix are filled with the training median inside the model pipeline
(`SimpleImputer(strategy="median")`), so the fold that scores a crown never sees
that crown's own value.

### 4.2 Predictors (14, all available cohort-wide; LCZ enters as dummies)

| feature | definition | available for |
|---|---|---|
| `h_mean`, `h_max`, `h_min`, `h_span` | mean, maximum, minimum and range of the per-flight heights (m) | every crown |
| `h_last` | height in the latest flight with a measurement (m) | every crown |
| `gain_signed` | latest minus earliest measured height (m), signed | every crown |
| `overstory_frac` | share of measured years the crown reaches 0.65 of the 20 m neighbourhood canopy top | every crown |
| `lcz` | WUDAPT Local Climate Zone class, one-hot encoded | every crown |
| `d_stream_ft`, `d_lynx_ft` | distance to stream and to the LYNX line (ft, EPSG:2264) | every crown |
| `crown_area_m2` | measured 2025 crown area (m²); **never** the 0.50 synthetic layer | 10,729 crowns |
| `area_available` | 1 when the measured crown area exists, else 0 | every crown |
| `svf_2025`, `pave_2025` | 2025 sky view factor and pavement share in the 20 m buffer | every crown |

### 4.3 The equation on the figure: a general linear growth model

The figure prints one general model, fitted to the cohort, instead of the
classifier's vote-share formula, which stacked four tuning constants (500 trees,
leaf size 3, threshold 0.40, balanced weights). The fitted model is

```
y_i = beta0 + beta1 * H_i + beta2 * O_i + eps_i,        eps_i ~ N(0, sigma^2)
```

with

| symbol | meaning | units |
|---|---|---|
| `y_i` | signed annual height gain 2007–2025, `(H_2025 - H_2007) / 18` | m yr⁻¹ |
| `H_i` | height in the 2007 flight | m |
| `O_i` | overstory fraction: share of measured years the crown reaches 0.65 of the 20 m neighbourhood canopy top | 0–1 |
| `eps_i` | residual, mean zero, constant variance | m yr⁻¹ |

**How the parameters are estimated.** Ordinary least squares on every cohort
crown that has both flights and an overstory fraction — **n = 14,423** of the
33,488 crowns, no imputation and no synthetic value. The estimator is
`beta_hat = (X'X)⁻¹ X'y` with `X = [1, H, O]`; the residual variance is
`sigma_hat² = RSS / (n - 3)` and the standard errors are
`sqrt(diag(sigma_hat² (X'X)⁻¹))`. The same fit is recomputed on every figure
build by `fit_growth_model()`.

| parameter | estimate | SE | t |
|---|---|---|---|
| `beta0` (intercept) | −0.3905 | 0.0328 | −11.9 |
| `beta1` (2007 height) | −0.01427 | 0.00056 | −25.7 |
| `beta2` (overstory fraction) | +0.7318 | 0.0338 | +21.6 |
| R² | 0.063 | | |
| n | 14,423 | | |

The linear form follows the height-growth model family reviewed by Zeide (1993,
*For. Sci.* 39:594–616, doi:10.1093/forestscience/39.3.594); the estimation and
inference are standard least squares. Reading the fit on the data's own scale:
each additional metre of 2007 height lowers the annual gain by 0.0143 m yr⁻¹
(±0.0011, 95 %), a crown in full overstory gains 0.732 m yr⁻¹ more than one with
none (±0.066), and at the median crown (H = 10.7 m, O = 1.00) the model returns
**+0.189 m yr⁻¹**, inside the 0.089–0.213 m yr⁻¹ range of the four measured
group means.

R² = 0.063 is reported as it is: height and canopy position describe a real but
small share of growth variation, which is why the figure also reports group means
with standard errors rather than relying on the fitted line alone. The model is a
descriptive baseline for the cohort, not a growth forecast.

### 4.4 Group assignment: random forest

Assignment is a random forest of 500 bootstrap trees grown on the 736 inventory
labels, with `min_samples_leaf = 3`, Gini splits and
`class_weight="balanced_subsample"` (Breiman 2001, *Mach. Learn.* 45:5–32,
doi:10.1023/A:1010933404324). Balanced weights are needed because conifers hold
61 of 736 labels; without them the forest answers group 1 or 4 for almost every
crown. A crown is assigned the class that most trees vote for when that vote
share reaches 0.40, and is left in group 0 otherwise. That rule is applied in
`assign_model_groups()` and described here in prose; it is no longer printed on
the figure, so the figure's only equation is the fitted growth model above.

### 4.5 Cross-validated accuracy (out-of-fold, 5 folds)

`StratifiedKFold(n_splits=5, shuffle=True, random_state=20251202)`; every number
below is computed on crowns the model did not see in that fold.

| metric | value |
|---|---|
| accuracy | **0.410** |
| balanced accuracy | **0.387** |
| macro F1 | **0.386** |
| chance (4 groups) | 0.250 |
| majority-class baseline (all group 4) | 0.357 |

Per class, out-of-fold:

| group | n | precision | recall | F1 |
|---|---|---|---|---|
| 1 Large hardwoods | 197 | 0.434 | 0.437 | 0.435 |
| 2 Fast-growing hardwoods | 215 | 0.387 | 0.344 | 0.365 |
| 3 Conifers | 61 | 0.290 | 0.295 | 0.293 |
| 4 Understory | 263 | 0.435 | 0.472 | 0.453 |

The forest beats the majority baseline by 5 points of raw accuracy and beats
chance by 14 points of balanced accuracy, but it is a weak classifier: precision
and recall sit near 0.3–0.47 in every group, and conifers are the hardest class.
This is reported as measured. An earlier version of this audit reached 0.59
accuracy, but only by using inventory DBH on 147 crowns — a predictor that does
not exist for any crown the model is meant to label. That version is withdrawn.

### 4.6 Threshold, coverage and assignment

`tau = 0.40` is the operating point. On held-out crowns it keeps **37.9 %** of
them at **0.448** accuracy. Raising the cut-off trades coverage for accuracy:
fewer crowns clear a higher bar, and the composition becomes a description of a
small, self-selected subset. The trade is disclosed rather than hidden: a crown
assigned at `tau = 0.40` is right about 45 % of the time, which is better than
chance (0.250) and better than always answering "understory" (0.357), but it is
not a botanical identification.

Assignment on the cohort:

| group | inventory-labelled | model-assigned (p ≥ 0.40) |
|---|---|---|
| 1 Large hardwoods | 197 | 2,891 |
| 2 Fast-growing hardwoods | 215 | 2,214 |
| 3 Conifers | 61 | 2,664 |
| 4 Understory | 263 | 2,209 |
| **assigned** | **736** | **9,978** |
| below threshold (group 0) | — | 22,774 |

The four model-assigned counts sit inside a 1.31× range (2,209–2,891), so the
contrasted groups are of comparable size rather than 1,000 against 2,000.

Two cautions are part of the result, not a footnote:

* **Model counts are not a prevalence estimate.** Balanced class weights lift the
  rare groups, so conifers take 26.7 % of the model-assigned crowns against 8.3 %
  of the inventory labels. The composition panel reports what the classifier
  assigns, at the accuracy above, not how much of Charlotte is conifer.
* **Model labels never enter the growth panel.** Panel (b) is computed only on
  the 736 measured labels, because a probabilistic group cannot supply a growth
  rate for a group.

The assignment is written to `step2_1_funcgroup_model_2025.csv` (metrics and
counts) and carried in the figure's working frame as `model_group`,
`model_prob`, `group_final` and `group_source` (`inventory` / `model` / `none`).
The canonical `func_group` column is **not** overwritten: downstream steps keep
working on measured labels only.

## 5. Why crowns remain unassigned

1. **Coverage, not a radius failure.** The unlabelled crowns sit a median
   **501 ft** from the nearest of 199,552 inventory records (25th percentile
   196 ft, 75th 1,418 ft, 90th 3,073 ft). The inventory is a street-tree
   inventory; the cohort is a set of 2002 canopy patches spread across the whole
   city, most of them in yards, parks and woodlands that the inventory does not
   visit. No radius short of hundreds of feet reaches them, and a label borrowed
   from hundreds of feet away would name a different tree.
2. **Population, not sample size.** Even the corrected, complete 20 ft / 40 ft
   join labels only 2.20 % of crowns; widening to 25 / 50 ft would keep 869
   crowns (133 more) while making the assignment progressively less plausible,
   and was not adopted.
3. **Structure carries the taxonomy only partly.** Section 4: balanced accuracy
   0.387, macro F1 0.386, conifer F1 0.293, and at best 0.448 accuracy among the
   37.9 % of held-out crowns that clear p ≥ 0.40. Height and crown geometry
   separate understory from the canopy better than they separate large from
   fast-growing hardwoods, and conifers are the weakest class. The model therefore
   assigns a probabilistic group to 9,978 crowns, not a species label.
4. **Two kinds of group 0.** The 22,774 crowns below the probability threshold
   keep group 0 and are counted as such; the 9,978 model-assigned crowns carry the
   probability that produced them (`model_prob`), so the panel can show them
   without implying they are measured. The labelled subset is still described as
   street-tree crowns rather than as the cohort: the 14,016 unlabelled crowns
   measured in both 2007 and 2025 gain +0.160 m yr⁻¹ against +0.089 to +0.213
   m yr⁻¹ in the four labelled groups, so the labelled subset is not a random
   sample of the cohort, and no growth rate is computed from model labels.

---

## 6. Annualised height growth rate

For a crown measured in both flights, the signed annual rate is

```
gain_2007_2025 (m yr^-1) = ( H_2025_m - H_2007_m ) / ( 2025 - 2007 )
                         = ( H_2025_m - H_2007_m ) / 18
```

Rules enforced in `func_group_panel()`:

* both heights must be finite and come from the same `Tree_ID` (no carried-forward
  value, no interpolation, no synthetic crown);
* the difference is **later minus earlier**, so a decline is negative; no `abs()`
  and no modulus is applied anywhere to a change metric;
* 2002 height is **not** used as a baseline: that layer holds 1,441 distinct
  values across 33,488 crowns and is a stand-level field, not a per-crown
  measurement;
* every labelled crown with both flights enters its group — the group is not cut
  to a common n, and the group n is printed above its bar;
* the error bar is ±1 standard error, `sd(ddof=1) / sqrt(n)`;
* group sizes 95 / 112 / 42 / 158 differ by up to 3.8×, so the figure also plots
  an equal-n check: a seeded (`20251202`) random sample of 42 crowns per group,
  drawn once and shown as open diamonds beside the full-sample means. It is a
  check on the contrast, not a replacement for the full sample.

Result (all labelled crowns with both flights, n = 407 of 736):

| group | n | mean (m yr⁻¹) | ±1 SE | median (m yr⁻¹) |
|---|---|---|---|---|
| 1 Large hardwoods | 95 | +0.100 | 0.040 | +0.166 |
| 2 Fast-growing hardwoods | 112 | +0.132 | 0.028 | +0.169 |
| 3 Conifers | 42 | +0.213 | 0.032 | +0.221 |
| 4 Understory | 158 | +0.089 | 0.019 | +0.107 |
| unlabelled reference | 14,016 | +0.160 | 0.003 | — |

Conifers grow fastest and understory slowest, a 0.124 m yr⁻¹ spread between the
two extremes; group 1 and group 4 differ by 0.011 m yr⁻¹, well inside one SE, and
are not separable in this sample.

Equal-n check (42 crowns per group, seeded): +0.150 (SE 0.051) / +0.118 (0.052) /
+0.213 (0.032) / +0.057 (0.051) m yr⁻¹. With the same number of crowns behind
every group the order is unchanged — conifers first, understory last — while
large hardwoods and understory move apart (+0.093 m yr⁻¹, about 1.3 combined SE)
and groups 1 and 2 draw closer. The ordering does not depend on group size; the
precise spacing between groups 1, 2 and 4 does.

---

## 7. Figure specification

* Path: `H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\step2_1_species_functional_groups_2025.jpg`
* Format: JPG, 300 DPI, RGB, white background, 4364 × 2719 px.
* Header: one general equation, monospaced plain text with no LaTeX macros and no
  unrendered symbols — the fitted linear growth model of section 4.3,
  `y_i = beta0 + beta1 * H_i + beta2 * O_i + eps_i`, followed by its estimated
  parameters with standard errors (`beta0 = -0.390 (0.033)`, `beta1 = -0.0143
  (0.0006)`, `beta2 = +0.732 (0.034)`), `R^2 = 0.063`, `n = 14,423`, and a line
  defining the symbols. The classifier is described in the caption in words with
  its hyperparameters and citations (Breiman 2001; Ørka et al. 2009; Fassnacht et
  al. 2016; Alonzo et al. 2014; Zeide 1993), not as a second formula.
* Panel (a): composition on a log crown axis, inventory labels (197 / 215 / 61 /
  263) against model-assigned crowns (2,891 / 2,214 / 2,664 / 2,209), counts above
  every bar, hatched bars for model labels; the 22,774 crowns below the threshold
  are a stated count in the caption.
* Panel (b): signed annual height gain 2007–2025 on the 736 measured labels, mean
  ± 1 SE with n above each bar, plus the seeded equal-n (n = 42) check as open
  diamonds, zero line, Okabe–Ito palette (blue, vermillion, bluish green, orange).
* Readability: 17.5 pt title, 14 pt equation line, 10.2 pt caption block, 14 pt
  panel titles, 13 pt axis labels, 12–12.5 pt ticks, 11–12 pt bar callouts.
* No PNG is written, and no `_2` / `_3` / `_4` variant is produced; the figure is
  saved through a single `save()` call at 300 DPI.

---

## 8. Reproducing the figure

```bash
# 1. refresh the species columns with the corrected 20 ft / 40 ft join
python codes\_rerun_species_assign_2025.py

# 2. rebuild the figure and its table from the saved step-2 tables
python -c "import importlib.util,pandas as pd; \
spec=importlib.util.spec_from_file_location('m','codes/step2_1_2_lcz_species_anomaly_2025.py'); \
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); \
d1=pd.read_csv(m.OUT_21); d2=pd.read_csv(m.OUT_22); \
d1=d1.merge(d2[['Tree_ID']+[f'H_{y}_m' for y in m.YEARS]],on='Tree_ID',how='left'); \
m.fig_functional_groups(d1)"
```

Model audit (section 4 numbers): `python codes\_audit_funcgroup_model2_2025.py`
(superseded: `_audit_funcgroup_model_2025.py`, which used inventory DBH).
Join audit (section 2): `python codes\_audit_funcgroup_radius_2025.py`.
Crown-radius test (section 2.3): `python codes\_audit_funcgroup_expand_2025.py`.

Seed `20251202` fixes the cross-validation folds, the forest and the equal-n
subsample; the join, the group rules, the threshold rule and the growth
calculation are deterministic and contain no other random draw. `fig_functional_groups`
trains the forest on every call, so re-running it reproduces section 4 exactly.

---

## 9. Deliberate exclusions

* **2002 height** is not used for growth (stand-level field, see section 6).
* **2023 and 2025 crown volume** are not used: volume is only ever
  0.2215 × measured height × measured crown area on measured crowns, and this
  figure plots no volume.
* **The 0.50 synthetic crown layer** is never read.
* **Crowns outside the City of Charlotte boundary** are excluded before any
  species work.
* Groups are not stratified by any administrative subdivision; the only grouping
  in the figure is the four functional groups plus the unlabelled group 0.
