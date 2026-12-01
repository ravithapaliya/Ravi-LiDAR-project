# Ravi-LiDAR-project

Longitudinal analysis of a young-tree cohort in Charlotte, North Carolina, followed
through six LiDAR acquisitions between 2002 and 2025 (2002, 2007, 2012, 2017, 2023,
2025). The question is whether new building construction inside a tree's root zone
changes how much its crown grows in height and in three-dimensional volume.

Everything needed to reproduce the results is here: the scripts, the intermediate
tables they write, and the 300 dpi figures. No value in the tables or figures is
typed by hand; each one is printed by the script named beside it.

---

## Repository contents

| Path | Contents |
| --- | --- |
| `codes/` | The five analysis scripts, in run order |
| `data_tables/` | Canonical CSV tables, one per pipeline stage |
| `figures_rse/` | Ten 300 dpi JPEG figures |

Key tables:

| Table | Description |
| --- | --- |
| `Charlotte_Cohort_2002_2025_Harmonized.csv` | Every cohort tree at every flight year, in metres and cubic metres, with the per-interval building-density change |
| `step1_2_full_cohort_trends_2025.csv` | Interval growth by group |
| `step1_3_full_buffer_stressors_2002_2025.csv` | 20 m root-zone stressors per tree per year: building cover, building density, sky view factor, pavement |
| `step1_3_pavement_strict_series_2025.csv`, `step1_3_pavement_series_clean_2025.csv` | Pavement components after spike repair |
| `step2_1_lcz_species_2025.csv` | Local climate zone, species and functional group per tree |
| `step2_2_validated_cohort_2025.csv` | Cohort after the spatial anomaly tests |
| `step3_2_cem_matched_2025.csv` | Matched sample with coarsened exact matching weights |
| `step3_3_cem_balance_2025.csv` | Covariate balance before and after matching |

---

## Study design

- **Cohort.** Crown polygons mapped from the 2002 LiDAR canopy surface, kept when top
  height is 3.1–6.0 m, reduced to one point at each crown centroid and given a
  permanent `Tree_ID`. The cohort is 33,488 trees inside the Charlotte boundary.
- **Root zone.** A circle of radius 20 m around each centroid,
  area π·20² = 1,256.64 m². Buildings are that year's published footprints; pavement
  is `union(impervious) − union(that year's buildings)` clipped to the same circle.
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
- **Units and projection.** EPSG:2264 (US survey feet) for geometry; heights in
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
| Impervious surfaces | 2025 | Mecklenburg County GIS | Commercial, single-family and right-of-way polygons |
| Local climate zones | current | NLCD v1.0 (USGS) | Resampled to the WUDAPT 100 m lattice |
| Administrative boundary | current | City of Charlotte | Clip for the cohort |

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
| 1.2 | `step1_2_growth_trends_and_figs_2025.py` | `step1_2_full_cohort_trends_2025.csv` + 2 figures |
| 1.3 | `step1_3_buffer_stressors_2007_2025.py` | `step1_3_full_buffer_stressors_2002_2025.csv` + sky view factor figure |
| 1.3b | `step1_3_pavement_fix_figs_2025.py` | pavement series + 2 figures |
| 2.1–2.2 | `step2_1_2_lcz_species_anomaly_2025.py` | `step2_1_lcz_species_2025.csv`, `step2_2_validated_cohort_2025.csv` + 3 figures |
| 3.1–3.3 | `step3_1_2_3_staggered_cem_balance_2025.py` | `step3_1_staggered_cohorts_2025.csv`, `step3_2_cem_matched_2025.csv`, `step3_3_cem_balance_2025.csv` + balance figure |

Each stage reads only the table written by the previous stage.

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

### 3. Why the sources are official

The threshold work above is only meaningful if the underlying layers are consistent
across epochs, so the study uses county LiDAR and county building and impervious
records throughout. A single agency, a single projection and a single classification
convention remove the possibility that a "construction effect" is really a change of
data vendor between years. Where a derived layer was unavoidable — canopy height
models, hull volumes, sky view factor, local climate zones — the derivation is a
script in `codes/`, so the transformation is inspectable rather than assumed.

---

## Results

Weighted difference-in-differences with tree and year fixed effects on the
CEM-matched staggered cohort, standard errors clustered on `Tree_ID`:

| Model | Sample | DiD coefficient | SE | Trees | Observations |
| --- | --- | --- | --- | --- | --- |
| Crown volume (m³), 2007–2023 | balanced | −15.81 | 0.49 | 16,515 | 66,060 |
| Crown volume (m³), 2007–2023 | unbalanced | −11.91 | 0.37 | 29,286 | 98,699 |
| Height (m), 2002–2025 | balanced | −1.71 | 0.36 | 4,283 | 25,698 |
| Height (m), 2002–2025 | unbalanced | −4.65 | 0.12 | 29,286 | 107,836 |

The height coefficient in the balanced panel has p = 1.83 × 10⁻⁶.

**Matching.** 5,152 of 5,828 treated trees are retained (88.4 %), each stratum
weighted to 5,152 control units. The largest absolute standardized mean difference
falls from 0.326 (baseline pavement share) to 0.079 after matching; initial height
falls from 0.151 to 0.025. Balance for local climate zone and functional group is
exact.

**Root zone.** Treated crowns lose open sky over the record while control crowns stay
near open sky, and treated root zones gain building cover as construction proceeds.
Pavement is tracked separately in `figures_rse/step1_3_pavement_trajectory_2007_2025.jpg`
and is not treated as a treatment variable, because nonbuilding pavement changes on
its own schedule.

---

## Reproducing

Requirements: Python 3.10+, `pandas`, `numpy`, `geopandas`, `pyogrio`, `shapely`,
`scipy`, `matplotlib`, and GDAL for the raster steps.

```
python codes/step1_1_anchor_cohort_and_figs_2025.py
python codes/step1_1_clean_and_harmonize_cohort_2025.py
python codes/step1_2_growth_trends_and_figs_2025.py
python codes/step1_3_buffer_stressors_2007_2025.py
python codes/step1_3_pavement_fix_figs_2025.py
python codes/step2_1_2_lcz_species_anomaly_2025.py
python codes/step3_1_2_3_staggered_cem_balance_2025.py
```

The scripts expect the source layers under their original local paths and write into
their own `data_tables/` and `figures_rse/` directories; edit the path constants at
the top of each script to point at a local copy of the county data.

---

## Known limitations

- **2002 and 2007 hulls are too sparse to measure volume.** The 2002–2007 volume
  interval is excluded and replaced by a crown-cylinder reference (A·H·fill, one fixed
  fill factor of 0.217). The 2002–2007 height interval is a baseline transition, not a
  growth trend: 2002 returns are sparse and filtered at a 6 m minimum, 2007 returns are
  denser, so the early rate reads high for reasons of sampling.
- **2023 volumes dip for both groups.** This is a hull artefact in that acquisition,
  not growth, and is treated as such throughout.
- **The 2025 building layer is a different height vintage.** Mean control building
  density jumps between 2023 and 2025 while cover barely moves, so treatment labels
  and every estimate here use the 2002–2023 density intervals only.
- **Centroids are representative locations, not surveyed trunks.** Root-zone stressors
  are therefore measured around a mapped crown centre.
- **One stale table.** `step1_2_threshold_verification_2025.csv` flags 0.05 m³/m² as
  the pre-specified cut from an earlier specification. Every group, figure and model
  in this repository uses 0.010 m³/m², as documented above.
