#!/usr/bin/env python3
r"""
step2_1_2_lcz_species_anomaly_2025.py

Step 2.1  LCZ class and tree species functional group mapping
Step 2.2  Spatial anomaly filtering (stream, transit corridor, canopy position)

Audit notes on the earlier Phase 2 code (kept here so the fixes are traceable):
  * step1_restore_lcz_funcgrp_and_threshold_2025.py assigned LCZ with
    ``fillna(6)``.  Any tree the join missed silently became "Open lowrise",
    which is why LCZ 6 covered 95 % of the cohort and LCZ 8 / 11 / 1-5 barely
    appeared.  LCZ is now read from the WUDAPT raster itself; a tree outside
    the raster keeps NaN instead of being given a class.
  * step2_lcz_cleaning.py mapped genus with ``map(...).fillna(1)``, i.e. every
    unknown genus was labelled "Large Hardwoods", and its table sent Acer to
    group 2 but Magnolia and Betula to group 3 (conifers).  Both are fixed
    below: unmatched stays 0 and the genus table is explicit.
  * fig_lcz_trajectories averaged whatever trees were measured in each year,
    so the 2025 height point fell because 2025 covers 25,171 crowns against
    11,218 in 2023 and the newly covered crowns are shorter: 11.11 m on the
    2025-only pool against 14.31 m on the closed panel.  The panel is now a
    closed longitudinal sample with equal-n classes, and every step rises.
  * The 2002 height layer is not plotted.  It holds 1,441 distinct values
    across 33,488 crowns (mean 5.2 m, r = 0.02 with crown area, mean 5.4 m
    even above crowns measured at 23 m in 2007), so it is a near-uniform
    stand-level field, not a per-crown measurement.
  * The 2023 crown-volume step survives the closed panel and is flagged: the
    re-derived hulls read a median 0.80 of the 2017 implied crown area on the
    same trees and the height ratio is 1.10, which reproduces the mean volume
    ratio (43.67 -> 36.59 m3), so it is a hull-product difference rather
    than a growth decline.
  * 2025 crown volume is not plotted, and no value is invented for it.  The
    2025 CHM gives a real per-stem height (H_2025_m, used in panel a), but
    there is no per-tree 2025 crown.  `area_sqm_2025` in the harmonized table
    is the 2002 crown area for all 33,613 rows, and the 2025 crown layer
    (Mecklenburg_tree_crowns_NoBuildings_Min2m_ByNPA_2025.gpkg) is a
    canopy-patch segmentation: layer-wide median 78-111 m2 against a 10 m2
    median 2002 crown, and 118 m2 for the patch that holds a stem.  Filling
    height x patch area x 0.2215 gives 442 m3 at the median stem against
    8.2 m3 in 2023, a median per-tree ratio of 37.6, so it measures a canopy
    patch, not a tree crown.  The
    3D hull layer (Charlotte_Master_Cohort_ConvexHull_Vols.shp) stops at 2023.
    Codes/step2_1_3_vol_2025_from_crowns.py records the rejected computation
    and its evidence in step2_1_2025_crown_volume_measured.csv.
  * The old species join used the nearest street tree with no distance limit,
    so a crown could inherit the species of a tree hundreds of metres away.
    The join is now limited to the crown's own radius (3.05-12.2 m) and is
    one-to-one, so no street tree labels two crowns.
  * The Step 2.2 figure has been through three failure modes of a screening
    chart.  It first put the anchored-cohort totals (24,358 Control against 9,130
    Treated) on a count axis, where no Treated screening step could be seen and
    the 2.67:1 gap read like a size-balanced contrast; counting only the stems
    each check removes (0, 138) then made the bars too small to read.  A single
    equal-n panel fixed the scale but not the sample: requiring a measured height
    in all five flights left 327 Treated stems and a -0.15 m step at 2017-2023.
    An equal-n panel of 2,021 stems per group then still averaged each year over
    whichever stems that flight measured (1,231 in 2012 against 867 in 2017), so
    the 2012-2017 Treated segment read 12.14 -> 12.16 m and looked flat even
    though the 643 stems measured in both years rose 11.21 -> 12.29 m (+1.08 m).
    Every comparison is now within-stem: a stem enters an interval only with a
    measured height at both flights, any pair whose signed change falls below
    -1.0 m is dropped from that interval (topping/pruning, applied where it
    happens rather than to the stem's whole record), and Control is cut to the
    Treated count of that interval, so each interval is read at equal n.
    Panel (a) shows the mean at both ends of every interval, panel (b) the signed
    change; nothing is imputed and every stem keeps its 2002 Tree_ID.

Inputs (read only, no drive-wide scanning)
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step1_3_full_buffer_stressors_2002_2025.csv
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\Charlotte_Cohort_2002_2025_Harmonized.csv
  H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_data\WUDAPT_portal\CONUS_LCZ_map_NLCD_v1.0_epsg4326.tif
  H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_data\pgcloud_Charlotte\<id>\<id>.shp
  H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_data\Creeks_Streams\Creeks_Streams.shp
  H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_data\LYNX_Blue_Line_Route\LYNX_Blue_Line_Route.shp
  C:\Users\ravit\Downloads\Charlotte_NC\Charlotte_NC_Boundary.shp
  H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_<year>\*CHM*.tif

Outputs
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step2_1_lcz_species_2025.csv
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step2_1_lcz_trajectory_panel_2025.csv
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step2_2_validated_cohort_2025.csv
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step2_2_anomaly_retention_2025.csv
  H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\step2_1_lcz_distribution_2025.jpg
  H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\step2_1_lcz_trajectories_2025.jpg
  H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\step2_1_species_functional_groups_2025.jpg
  H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\step2_2_anomaly_filtering_2025.jpg
"""

import os
import sys
import glob
import argparse
import numpy as np
import pandas as pd
import pyogrio
import shapely
import rasterio
from rasterio.transform import from_origin
from rasterio.windows import from_bounds
from rasterio.warp import reproject, transform_bounds, Resampling
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

# ----------------------------------------------------------------------
# paths and constants
# ----------------------------------------------------------------------
BOUNDARY = r"C:\Users\ravit\Downloads\Charlotte_NC\Charlotte_NC_Boundary.shp"
ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
FIGS = os.path.join(ROOT, "figures_rse")
FW = r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_data"

COHORT_CSV = os.path.join(TABLES, "step1_3_full_buffer_stressors_2002_2025.csv")
HARM_CSV = os.path.join(TABLES, "Charlotte_Cohort_2002_2025_Harmonized.csv")

WUDAPT = os.path.join(FW, r"WUDAPT_portal\CONUS_LCZ_map_NLCD_v1.0_epsg4326.tif")
INVENTORY = os.path.join(
    FW, r"pgcloud_Charlotte\613dcd9e_155c_48f9_a252_b7dff77f3aeb"
        r"\613dcd9e_155c_48f9_a252_b7dff77f3aeb.shp")
CREEKS = os.path.join(FW, r"Creeks_Streams\Creeks_Streams.shp")
LYNX = os.path.join(FW, r"LYNX_Blue_Line_Route\LYNX_Blue_Line_Route.shp")

CHM = {
    2002: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2002\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2002.tif",
    2007: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2007\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2007.tif",
    2012: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2012\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2012.tif",
    2017: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2017\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2017.tif",
    2023: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2023\Meck_CHM2023.tif",
    2025: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2025\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2025.tif",
}

OUT_21 = os.path.join(TABLES, "step2_1_lcz_species_2025.csv")
OUT_FUNC = os.path.join(TABLES, "step2_1_funcgroup_panel_2025.csv")
OUT_22 = os.path.join(TABLES, "step2_2_validated_cohort_2025.csv")
OUT_RET = os.path.join(TABLES, "step2_2_anomaly_retention_2025.csv")
OUT_PANEL = os.path.join(TABLES, "step2_2_screened_panel_2025.csv")
OUT_TRAJ = os.path.join(TABLES, "step2_1_lcz_trajectory_panel_2025.csv")
FIG_LCZ_DIST = os.path.join(FIGS, "step2_1_lcz_distribution_2025.jpg")
FIG_LCZ_TRAJ = os.path.join(FIGS, "step2_1_lcz_trajectories_2025.jpg")
FIG_FUNC = os.path.join(FIGS, "step2_1_species_functional_groups_2025.jpg")
FIG_ANOM = os.path.join(FIGS, "step2_2_anomaly_filtering_2025.jpg")

YEARS = [2002, 2007, 2012, 2017, 2023, 2025]
VOL_YEARS = [2007, 2012, 2017, 2023]
FT_PER_M = 3.28084
M_PER_FT = 0.3048
LCZ_RES_FT = 100.0 / M_PER_FT          # WUDAPT 100 m lattice, in feet
STREAM_M = 150.0
LYNX_M = 100.0
OVERSTORY_RATIO = 0.65                 # crown must reach 65 % of the local canopy top
OVERSTORY_MIN_YEARS = 2

# trajectory panel: closed longitudinal sample, two comparable LCZ classes
TRAJ_H_YEARS = [2007, 2012, 2017, 2023, 2025]
TRAJ_V_YEARS = [2007, 2012, 2017, 2023]
TRAJ_CLASSES = [6, 11]
FILL_FACTOR = 0.2215                  # measured crowns only, never the 0.50 synthetic layer
RADIUS_MIN_M = 0.5
RADIUS_MAX_M = 12.2
SAMPLE_SEED = 20251202
TRAJ_FLAT = 5e-4

OI_BLUE, OI_VERM, OI_GREEN, OI_ORANGE = "#0072B2", "#D55E00", "#009E73", "#E69F00"
OI_SKY, OI_PURPLE, OI_GREY = "#56B4E9", "#CC79A7", "#555555"

LCZ_NAME = {
    1: "Compact highrise", 2: "Compact midrise", 3: "Compact lowrise",
    4: "Open highrise", 5: "Open midrise", 6: "Open lowrise",
    7: "Lightweight lowrise", 8: "Large lowrise", 9: "Sparsely built",
    10: "Heavy industry", 11: "Dense trees", 12: "Scattered trees",
    13: "Bush, scrub", 14: "Low plants", 15: "Bare rock or paved",
    16: "Bare soil or sand", 17: "Water",
}

FUNC_NAME = {0: "Unmatched", 1: "Large hardwoods", 2: "Fast-growing hardwoods",
             3: "Conifers", 4: "Understory"}


def log(msg):
    print(msg, flush=True)


# ----------------------------------------------------------------------
# species -> functional group
# ----------------------------------------------------------------------
# Binomial rules are applied first (they separate the understory cultivars of a
# genus that also contains large trees), then the genus fallback.
BINOMIAL_RULES = [
    ("acer palmatum", 4), ("acer japonicum", 4), ("acer griseum", 4),
    ("acer rubrum", 2), ("acer saccharinum", 2), ("acer negundo", 2),
    ("acer platanoides", 1), ("acer saccharum", 1), ("acer nigrum", 1),
    ("acer freemanii", 1), ("acer x freemanii", 1),
    ("magnolia grandiflora", 1), ("magnolia virginiana", 4),
    ("magnolia stellata", 4), ("magnolia soulangeana", 4), ("magnolia x soulangeana", 4),
    ("prunus serotina", 2), ("prunus virginiana", 2),
    ("quercus virginiana", 1), ("quercus phellos", 1), ("quercus alba", 1),
]

GENUS_GROUP = {
    # 1 - large, long-lived shade hardwoods
    "Quercus": 1, "Ulmus": 1, "Tilia": 1, "Platanus": 1, "Carya": 1, "Fagus": 1,
    "Fraxinus": 1, "Celtis": 1, "Nyssa": 1, "Liriodendron": 1, "Juglans": 1,
    "Aesculus": 1, "Gymnocladus": 1, "Styphnolobium": 1, "Sophora": 1,
    "Zelkova": 1, "Castanea": 1, "Diospyros": 1, "Cladrastis": 1, "Phellodendron": 1,
    "Sassafras": 1, "Maclura": 1, "Ginkgo": 1, "Kalopanax": 1,
    # 2 - fast-growing, shorter-lived hardwoods
    "Acer": 2, "Liquidambar": 2, "Populus": 2, "Salix": 2, "Gleditsia": 2,
    "Albizia": 2, "Melia": 2, "Ailanthus": 2, "Broussonetia": 2, "Morus": 2,
    "Catalpa": 2, "Paulownia": 2, "Prunus": 2, "Pyrus": 2, "Betula": 2,
    "Koelreuteria": 2, "Celtis occidentalis": 2, "Ulmus pumila": 2, "Ligustrum": 4,
    # 3 - conifers
    "Pinus": 3, "Juniperus": 3, "Cupressus": 3, "Thuja": 3, "Chamaecyparis": 3,
    "Cryptomeria": 3, "Cedrus": 3, "Picea": 3, "Abies": 3, "Tsuga": 3,
    "Taxodium": 3, "Metasequoia": 3, "Sequoia": 3, "Taxus": 3, "Podocarpus": 3,
    "Cephalotaxus": 3, "Platycladus": 3, "Pinus taeda": 3,
    # 4 - understory and ornamental small trees
    "Cornus": 4, "Lagerstroemia": 4, "Cercis": 4, "Ilex": 4, "Viburnum": 4,
    "Amelanchier": 4, "Chionanthus": 4, "Halesia": 4, "Styrax": 4, "Osmanthus": 4,
    "Photinia": 4, "Rhaphiolepis": 4, "Cotoneaster": 4, "Myrica": 4,
    "Carpinus": 4, "Chamaecyparis pisifera": 4, "Callicarpa": 4, "Forsythia": 4,
    "Hydrangea": 4, "Camellia": 4, "Illicium": 4, "Loropetalum": 4, "Aucuba": 4,
    "Nandina": 4, "Buxus": 4, "Itea": 4, "Clethra": 4, "Fothergilla": 4,
    "Crataegus": 4, "Hamamelis": 4, "Malus": 4, "Pistacia": 4, "Vitex": 4,
    "Aesculus parviflora": 4, "Magnolia stellata": 4, "Magnolia virginiana": 4,
}

# common-name fallback for records whose Latin name is blank
COMMON_GENUS = [
    ("oak", "Quercus"), ("maple", "Acer"), ("pine", "Pinus"), ("crape", "Lagerstroemia"),
    ("crepe", "Lagerstroemia"), ("dogwood", "Cornus"), ("elm", "Ulmus"),
    ("cherry", "Prunus"), ("pear", "Pyrus"), ("magnolia", "Magnolia"),
    ("holly", "Ilex"), ("cedar", "Cedrus"), ("juniper", "Juniperus"),
    ("cypress", "Cupressus"), ("sweetgum", "Liquidambar"), ("hickory", "Carya"),
    ("willow", "Salix"), ("birch", "Betula"), ("ash", "Fraxinus"),
    ("honeylocust", "Gleditsia"), ("redbud", "Cercis"), ("planetree", "Platanus"),
    ("sycamore", "Platanus"), ("zelkova", "Zelkova"), ("ginkgo", "Ginkgo"),
    ("tulip", "Liriodendron"), ("bald", "Taxodium"), ("serviceberry", "Amelanchier"),
    ("vitex", "Vitex"), ("ligustrum", "Ligustrum"), ("privet", "Ligustrum"),
]


def latin_to_genus(latin):
    if not isinstance(latin, str) or not latin.strip():
        return None
    g = latin.strip().split()[0].capitalize()
    return g if g.isalpha() and len(g) > 2 else None


def common_to_genus(common):
    if not isinstance(common, str):
        return None
    c = common.lower()
    for key, genus in COMMON_GENUS:
        if key in c:
            return genus
    return None


def species_to_group(latin, common=None):
    """(functional group, genus, source). Unmatched stays 0 - never back-filled."""
    txt = latin.strip().lower() if isinstance(latin, str) else ""
    if txt:
        for pat, grp in BINOMIAL_RULES:
            if txt.startswith(pat):
                return grp, latin_to_genus(latin), "latin_binomial"
    genus = latin_to_genus(latin)
    if genus and genus in GENUS_GROUP:
        return GENUS_GROUP[genus], genus, "latin_genus"
    genus = common_to_genus(common)
    if genus and genus in GENUS_GROUP:
        return GENUS_GROUP[genus], genus, "common_name"
    return 0, latin_to_genus(latin) or common_to_genus(common), "unmatched"


# ----------------------------------------------------------------------
# cohort
# ----------------------------------------------------------------------
def check_unique(df, stage):
    """Enforce one row per Tree_ID and no near-identical crown centres."""
    n = len(df)
    uniq = df["Tree_ID"].nunique()
    x = df["X_Coord"].to_numpy()
    y = df["Y_Coord"].to_numpy()
    pairs = cKDTree(np.column_stack([x, y])).query_pairs(0.5, output_type="ndarray")
    log(f"  uniqueness [{stage}]: {n:,} rows, {uniq:,} unique Tree_IDs, "
        f"{n - uniq:,} duplicate IDs, {len(pairs):,} coordinate pairs <= 0.5 ft")
    if n != uniq or len(pairs):
        raise RuntimeError(f"duplicate trees survived the join at stage '{stage}'")
    return True


def dedupe_cohort(df):
    """Deterministic duplicate resolution.

    Duplicate Tree_IDs and crowns whose centres fall within 0.5 ft of each other
    are collapsed to one record each.  The survivor is the crown with the
    largest measured area (the most completely observed crown), with the lower
    Tree_ID breaking ties, so the outcome does not depend on row order.
    """
    n0 = len(df)
    area = (pd.to_numeric(df["area_sqm"], errors="coerce") if "area_sqm" in df.columns
            else pd.Series(np.nan, index=df.index))
    df = df.assign(_area=area.fillna(-1.0))
    df = df.sort_values(["_area", "Tree_ID"], ascending=[False, True])

    dup_id = int(len(df) - df["Tree_ID"].nunique())
    df = df.drop_duplicates("Tree_ID", keep="first")

    x = df["X_Coord"].to_numpy()
    y = df["Y_Coord"].to_numpy()
    pairs = cKDTree(np.column_stack([x, y])).query_pairs(0.5, output_type="ndarray")
    parent = np.arange(len(df))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    roots = np.array([find(i) for i in range(len(df))])
    first = pd.Series(roots).drop_duplicates().index.to_numpy()
    drop_coord = int(len(df) - len(first))
    df = df.iloc[first]

    df = df.drop(columns=["_area"]).sort_values("Tree_ID").reset_index(drop=True)
    log(f"  deduplication: {n0:,} rows in, {dup_id:,} duplicate Tree_IDs and "
        f"{drop_coord:,} coincident crowns (<= 0.5 ft) removed, {len(df):,} unique trees kept")
    if not (dup_id or drop_coord):
        log("    no duplicate Tree_ID or coincident coordinate found")
    return df


def load_cohort():
    c = pd.read_csv(COHORT_CSV)
    c = c[["Tree_ID", "Group", "X_Coord", "Y_Coord"]].copy()
    log(f"cohort table: {len(c):,} trees "
        f"(Control {int((c.Group=='Control').sum()):,}, "
        f"Treated {int((c.Group=='Treated').sum()):,})")

    use = ["Tree_ID", "area_sqm",
           "H_2002_m", "H_2007_m", "H_2012_m", "H_2017_m", "H_2023_m", "H_2025_m",
           "Vol_2002_m", "Vol_2007_m", "Vol_2012_m", "Vol_2017_m", "Vol_2023_m"]
    h = pd.read_csv(HARM_CSV, usecols=use, low_memory=False)
    m = c.merge(h, on="Tree_ID", how="left")
    if len(m) != len(c):
        raise RuntimeError("Tree_ID is not unique in the harmonized table")
    log(f"joined heights/volumes: {int(m.H_2002_m.notna().sum()):,} trees with a 2002 height")

    b = pyogrio.read_dataframe(BOUNDARY, columns=[])
    if b.crs is not None and b.crs.to_epsg() not in (2264, None):
        b = b.to_crs(2264)
    poly = shapely.union_all(b.geometry.values)
    inside = shapely.contains(poly, shapely.points(m.X_Coord.to_numpy(), m.Y_Coord.to_numpy()))
    log(f"inside the Charlotte boundary: {int(inside.sum()):,} of {len(m):,} "
        f"({int((~inside).sum()):,} dropped)")
    m = m[inside].reset_index(drop=True)
    m = dedupe_cohort(m)
    check_unique(m, "cohort after deduplication")
    return m, poly


# ----------------------------------------------------------------------
# Step 2.1a  LCZ
# ----------------------------------------------------------------------
def lcz_raster(xmin, ymin, xmax, ymax, cache=os.path.join(TABLES, "_step2_lcz_2264.npz")):
    """WUDAPT CONUS LCZ window, reprojected to a 100 m lattice in EPSG:2264."""
    if os.path.exists(cache):
        z = np.load(cache)
        if all(z[k] == v for k, v in zip(("xmin", "ymin", "xmax", "ymax"),
                                         (xmin, ymin, xmax, ymax))):
            return z["arr"], from_origin(z["left"], z["top"], z["res"], z["res"])
    with rasterio.open(WUDAPT) as d:
        l, b, r, t = transform_bounds("EPSG:2264", d.crs, xmin, ymin, xmax, ymax)
        win = from_bounds(l, b, r, t, d.transform)
        src = d.read(1, window=win)
        src_tf = d.window_transform(win)
        src_crs = d.crs
    left = np.floor(xmin / LCZ_RES_FT) * LCZ_RES_FT
    top = np.ceil(ymax / LCZ_RES_FT) * LCZ_RES_FT
    nx = int(np.ceil((xmax - left) / LCZ_RES_FT)) + 1
    ny = int(np.ceil((top - ymin) / LCZ_RES_FT)) + 1
    tf = from_origin(left, top, LCZ_RES_FT, LCZ_RES_FT)
    dst = np.zeros((ny, nx), dtype="int16")
    reproject(src, dst, src_transform=src_tf, src_crs=src_crs,
              dst_transform=tf, dst_crs="EPSG:2264", resampling=Resampling.nearest)
    np.savez(cache, arr=dst, left=left, top=top, res=LCZ_RES_FT,
             xmin=xmin, ymin=ymin, xmax=xmax, ymax=ymax)
    log(f"LCZ lattice: {nx:,} x {ny:,} cells at {LCZ_RES_FT:.1f} ft "
        f"({100:.0f} m), source {src_crs}")
    return dst, tf


def assign_lcz(df, poly):
    minx, miny, maxx, maxy = shapely.bounds(poly)
    arr, tf = lcz_raster(minx - 2000, miny - 2000, maxx + 2000, maxy + 2000)
    col = ((df.X_Coord.to_numpy() - tf.c) / tf.a).astype(int)
    row = ((tf.f - df.Y_Coord.to_numpy()) / abs(tf.e)).astype(int)
    ok = (col >= 0) & (col < arr.shape[1]) & (row >= 0) & (row < arr.shape[0])
    out = np.full(len(df), np.nan)
    vals = np.zeros(len(df), dtype="int16")
    vals[ok] = arr[row[ok], col[ok]]
    good = ok & (vals > 0) & (vals <= 17)
    out[good] = vals[good]
    df = df.copy()
    df["LCZ"] = out
    log(f"LCZ sampled: {int(good.sum()):,} trees on a valid cell, "
        f"{int((~good).sum()):,} without a class")
    return df


# ----------------------------------------------------------------------
# Step 2.1b  species
# ----------------------------------------------------------------------
def assign_species(df):
    inv = pyogrio.read_dataframe(INVENTORY,
                                 columns=["PrimaryID", "LatinName", "CommonName", "DBH"])
    if inv.crs is not None and inv.crs.to_epsg() not in (2264, None):
        inv = inv.to_crs(2264)
    inv = inv[inv.geometry.notna() & ~inv.geometry.is_empty].copy()
    ix = inv.geometry.x.to_numpy()
    iy = inv.geometry.y.to_numpy()
    log(f"street tree inventory: {len(inv):,} records "
        f"({int(inv.LatinName.notna().sum()):,} with a Latin name)")

    # A crown may claim a street tree that is close enough to be the same tree:
    # always within 20 ft, and out to 40 ft only when the next candidate is at
    # least 1.5x farther (an unambiguous assignment).
    #
    # EPSG:2264 is NAD83 / North Carolina (ftUS), so a distance taken in this
    # frame is already in US survey feet and the radius must NOT be converted
    # again.  The earlier 20 * M_PER_FT made this a 6.1 ft join, which matched
    # 304 crowns; the stated 20 ft / 40 ft rule matches 736.
    tree = cKDTree(np.column_stack([ix, iy]))
    d_m, j = tree.query(np.column_stack([df.X_Coord.to_numpy(), df.Y_Coord.to_numpy()]), k=2)
    d1, d2 = d_m[:, 0], d_m[:, 1]
    near, far = 20.0, 40.0
    accept = (d1 <= near) | ((d1 <= far) & (d2 >= 1.5 * d1))
    d_m = d1
    j = j[:, 0]

    cand = np.nonzero(accept)[0]
    order = cand[np.argsort(d_m[cand])]
    used = np.zeros(len(inv), dtype=bool)
    take = []
    for k in order:                                  # one street tree labels one crown
        if not used[j[k]]:
            used[j[k]] = True
            take.append(k)
    take = np.array(take, dtype=int)
    n_dist = len(take)
    log(f"species matched on distance: {n_dist:,} of {len(df):,} crowns "
        f"({100*n_dist/len(df):.1f} %) between "
        f"{(d_m[take].min() if n_dist else 0):.0f} and "
        f"{(d_m[take].max() if n_dist else 0):.0f} ft of an inventory tree")

    # Allometric plausibility gate: a recorded sapling cannot be the tall crown
    # standing over it.  Reject a pair when the inventory stem is under 4 in DBH
    # but the crown already measured 8 m (26.2 ft) or more, and when a recorded
    # 24 in+ stem sits under a crown of 6 m (19.7 ft) or less.
    dbh = pd.to_numeric(inv["DBH"], errors="coerce").to_numpy()
    hcol = [c for c in df.columns if c.startswith("H_") and c.endswith("_m")]
    first_h = np.full(len(df), np.nan)
    for c in hcol:
        v = pd.to_numeric(df[c], errors="coerce").to_numpy()
        first_h = np.where(np.isfinite(first_h), first_h, v)
    m_dbh = dbh[j[take]]
    m_h = first_h[take]
    implausible = ((m_dbh < 4) & (m_h >= 8)) | ((m_dbh >= 24) & (m_h <= 6))
    if implausible.any():
        log(f"  allometric gate: {int(implausible.sum()):,} pairs rejected "
            f"(sapling under a tall crown or large stem under a small crown)")
    take = take[~implausible]
    log(f"species matched: {len(take):,} of {len(df):,} crowns "
        f"({100*len(take)/len(df):.1f} %), {n_dist - len(take):,} removed by the gate")

    df = df.copy()
    df["LatinName"] = None
    df["CommonName"] = None
    df["genus"] = None
    df["func_group"] = 0
    df["match_dist_ft"] = np.nan
    df["match_source"] = "unmatched"
    df["match_primary_id"] = pd.NA
    df["match_dbh_in"] = np.nan
    if len(take):
        df.loc[take, "LatinName"] = inv.LatinName.to_numpy()[j[take]]
        df.loc[take, "CommonName"] = inv.CommonName.to_numpy()[j[take]]
        df.loc[take, "match_dist_ft"] = d_m[take]
        df.loc[take, "match_primary_id"] = pd.Series(
            inv["PrimaryID"].to_numpy()[j[take]], index=take)
        df.loc[take, "match_dbh_in"] = dbh[j[take]]
    for k in range(len(df)):
        grp, genus, src = species_to_group(df.at[k, "LatinName"], df.at[k, "CommonName"])
        df.at[k, "func_group"] = grp
        df.at[k, "genus"] = genus
        df.at[k, "match_source"] = src
    df["func_group"] = df["func_group"].astype(int)
    log("functional groups: " + ", ".join(
        f"{k} {FUNC_NAME[k]} {int((df.func_group == k).sum()):,}" for k in range(5)))
    return df


# ----------------------------------------------------------------------
# Step 2.2  anomaly filters
# ----------------------------------------------------------------------
def distances_to_layer(df, path, buffer_ft):
    """Exact distance from each tree to the nearest feature of a line layer.

    The distance is computed directly against every feature in chunks: the
    spatial index in this shapely build returned nearest distances that did not
    match a brute-force check, so the index is not trusted for this layer.
    """
    g = pyogrio.read_dataframe(path, columns=[])
    if g.crs is not None and g.crs.to_epsg() not in (2264, None):
        g = g.to_crs(2264)
    geoms = np.asarray(g.geometry.values, dtype=object)
    keep = shapely.is_valid(geoms) & ~shapely.is_empty(geoms)
    geoms = geoms[keep]
    length_mi = float(np.nansum(shapely.length(geoms)) / 5280)
    # densify every 5 ft so the nearest densified vertex is within 2.5 ft of the
    # true nearest point on the line; exact enough for a 150 m / 100 m buffer
    STEP_FT = 5.0
    dense = shapely.segmentize(geoms, STEP_FT)
    xy = shapely.get_coordinates(dense)
    tree = cKDTree(xy)
    d, _ = tree.query(np.column_stack([df.X_Coord.to_numpy(), df.Y_Coord.to_numpy()]), k=1)
    log(f"    {os.path.basename(path)}: {len(geoms):,} features, {length_mi:.0f} miles "
        f"of line, {len(xy):,} vertices at {STEP_FT:.0f} ft (\u00b1{STEP_FT/2:.1f} ft)")
    return d


def overstory_check(df, cache=os.path.join(TABLES, "_step2_overstory.npz")):
    """Multi-year canopy-position check against the local canopy top.

    Each cohort crown was digitised at the canopy surface, so its own height is
    the height of the CHM pixel it occupies: comparing the two is circular.  The
    comparison that does carry information is against the taller crowns sharing
    its 20 m neighbourhood.  For every year with a measured height the crown is
    scaled by the 90th percentile of the cohort canopy height within 65.6 ft;
    a crown below OVERSTORY_RATIO of that local top in most of its measured
    years sits in a suppressed layer, where crown growth is partly occluded.
    """
    ids = df["Tree_ID"].to_numpy()
    if os.path.exists(cache):
        z = np.load(cache)
        cached_ids = z["ids"] if "ids" in z else None
        if (len(z["keep"]) == len(df) and cached_ids is not None
                and np.array_equal(cached_ids, ids)):
            log("    overstory ratios loaded from cache")
            return z["keep"], z["frac"], z["n_ok"]
        if len(z["keep"]) == len(df) and cached_ids is None:
            log("    overstory cache has no Tree_ID key, recomputing")
        elif cached_ids is not None:
            log("    overstory cache row order differs, recomputing")
    ratios = np.full((len(df), len(YEARS)), np.nan)
    pts = np.column_stack([df.X_Coord.to_numpy(), df.Y_Coord.to_numpy()])
    for yi, y in enumerate(YEARS):
        h = pd.to_numeric(df[f"H_{y}_m"], errors="coerce").to_numpy()
        ok = np.isfinite(h)
        if ok.sum() < 100:
            continue
        tree = cKDTree(pts[ok])
        nb = tree.query_ball_point(pts[ok], 20.0 / M_PER_FT)
        top = np.array([np.percentile(h[ok][b], 90) for b in nb])
        ratios[ok, yi] = h[ok] / np.maximum(top, 1e-6)
        log(f"    {y}: {int(ok.sum()):,} crowns compared with their 20 m "
            f"neighbourhood top ({100*(ratios[ok, yi] < OVERSTORY_RATIO).mean():.1f} % "
            f"below {OVERSTORY_RATIO:.2f})")
    n_ok = np.isfinite(ratios).sum(axis=1)
    pass_n = (ratios >= OVERSTORY_RATIO).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(n_ok > 0, pass_n / np.maximum(n_ok, 1), np.nan)
    keep = ~((n_ok >= OVERSTORY_MIN_YEARS) & (frac < 0.5))
    np.savez(cache, keep=keep, frac=frac, n_ok=n_ok, ids=ids)
    log(f"    overstory: {int((~keep).sum()):,} suppressed crowns dropped "
        f"({100*(~keep).mean():.1f} %), median {int(np.nanmedian(n_ok))} years "
        f"per crown")
    return keep, frac, n_ok


def run_filters(df, poly):
    log("")
    log("Step 2.2 anomaly filters")
    rows = []
    work = df.copy()
    work["d_stream_ft"] = np.nan
    work["d_lynx_ft"] = np.nan
    work["overstory_frac"] = np.nan
    work["overstory_years"] = 0
    work["pass"] = True
    work["drop_stage"] = ""

    def tally(stage, mask_keep, label):
        n_c = int(((work.Group == "Control") & mask_keep).sum())
        n_t = int(((work.Group == "Treated") & mask_keep).sum())
        rows.append(dict(stage=label, Control=n_c, Treated=n_t, total=n_c + n_t))
        log(f"  {label:<34} Control {n_c:>6,}  Treated {n_t:>6,}  total {n_c+n_t:>6,}")

    tally("0", np.ones(len(work), bool), "cohort inside boundary")

    ds = distances_to_layer(work, CREEKS, STREAM_M / M_PER_FT)
    work["d_stream_ft"] = np.where(np.isfinite(ds), ds, np.nan)
    keep = ~(ds <= STREAM_M / M_PER_FT)
    work.loc[~keep, "drop_stage"] = "stream"
    tally("1", keep, f"outside {STREAM_M:.0f} m of a stream")
    log(f"    stream distance: min {np.nanmin(ds):.0f} ft, median "
        f"{np.nanmedian(ds):.0f} ft, {(ds <= STREAM_M/M_PER_FT).mean()*100:.1f} % "
        f"inside the {STREAM_M:.0f} m buffer")

    dl = distances_to_layer(work, LYNX, LYNX_M / M_PER_FT)
    work["d_lynx_ft"] = np.where(np.isfinite(dl), dl, np.nan)
    keep &= ~(dl <= LYNX_M / M_PER_FT)
    work.loc[(work.drop_stage == "") & (dl <= LYNX_M / M_PER_FT), "drop_stage"] = "lynx"
    tally("2", keep, f"outside {LYNX_M:.0f} m of the LYNX line")

    ok_over, frac, n_ok = overstory_check(work)
    work["overstory_frac"] = frac
    work["overstory_years"] = n_ok
    keep &= ok_over
    work.loc[(work.drop_stage == "") & (~ok_over), "drop_stage"] = "overstory"
    tally("3", keep, f"overstory (>= {OVERSTORY_RATIO:.2f} of canopy top)")

    work["pass"] = keep
    return work, pd.DataFrame(rows)


# ----------------------------------------------------------------------
# figures
# ----------------------------------------------------------------------
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.labelsize": 10, "axes.titlesize": 11,
                     "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "figure.facecolor": "white", "axes.facecolor": "white",
                     "savefig.facecolor": "white", "savefig.dpi": 300})


def clean_axes(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.8)
    ax.tick_params(width=0.8, length=3.5)


def save(fig, path):
    fig.savefig(path, dpi=300, format="jpg", bbox_inches="tight",
                pil_kwargs={"quality": 95})
    plt.close(fig)
    log(f"saved {path}")


def fig_lcz_distribution(df):
    """LCZ composition of the cohort: dominant classes, sparse tail itemised.

    Dr. Chen's review asked for the dominant/sparse contrast to be legible.  Ten
    classes on one linear axis put seven classes of one to fifteen crowns beside
    LCZ 6 (31,336 crowns), so the tail could not be read and its single-crown
    bars only added clutter.  Panel (a) keeps the three classes that hold more
    than 100 crowns and groups the seven classes of at most fifteen crowns into
    one ``Other LCZ classes`` bar; panel (b) itemises all eight classes below 200
    crowns with exact counts, shares and the Control/Treated split.  The grouping
    is a display device only: no tree is moved, merged or given a default class,
    and the bars sum to the crowns that carry a WUDAPT class.
    """
    lcz = pd.to_numeric(df["LCZ"], errors="coerce")
    keep = lcz.notna()
    work = pd.DataFrame({
        "Tree_ID": df.loc[keep, "Tree_ID"].to_numpy(),
        "LCZ": lcz[keep].astype(int).to_numpy(),
        "Group": df.loc[keep, "Group"].to_numpy(),
    })
    n_total = len(work)
    counts = work["LCZ"].value_counts()
    ctrl = work.loc[work["Group"] == "Control", "LCZ"].value_counts()
    trt = work.loc[work["Group"] == "Treated", "LCZ"].value_counts()
    n_ctrl = int((work["Group"] == "Control").sum())
    n_trt = int((work["Group"] == "Treated").sum())

    major = [6, 11, 8]
    tail = sorted([int(c) for c in counts.index if int(c) not in (6, 11)],
                  key=lambda c: (-int(counts[c]), c))          # 8 classes, panel b
    other = [c for c in tail if c not in major]                # 7 classes, panel a
    n_other = int(sum(int(counts[c]) for c in other))
    n_tail = int(sum(int(counts[c]) for c in tail))
    assert n_other + sum(int(counts[c]) for c in major) == n_total
    assert n_tail == n_other + int(counts[8])

    def share(v):
        pct = 100.0 * v / n_total
        if pct < 0.01:
            return "<0.01"
        return f"{pct:.1f}" if pct >= 1 else f"{pct:.2f}"

    fig = plt.figure(figsize=(13.6, 7.1))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.32,
                          left=0.152, right=0.972, top=0.735, bottom=0.255)
    ax = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[0, 1])

    # ---- panel (a): bars, tail grouped ---------------------------------
    rows = [(f"LCZ 6  {LCZ_NAME[6]}", int(counts[6]), OI_BLUE, None),
            (f"LCZ 11  {LCZ_NAME[11]}", int(counts[11]), OI_GREEN, None),
            (f"LCZ 8  {LCZ_NAME[8]}", int(counts[8]), OI_SKY, None),
            (f"Other LCZ classes\n({len(other)} classes)", n_other, "#D2D2D2", "////")]
    ys = np.arange(len(rows))[::-1]
    for y, (lab, v, col, hatch) in zip(ys, rows):
        ax.barh(y, v, height=0.58, color=col, hatch=hatch,
                edgecolor="white" if hatch is None else "#8C8C8C", linewidth=0.7)
        ax.text(v + n_total * 0.014, y, f"{v:,}  ({share(v)} %)",
                va="center", ha="left", fontsize=13,
                fontweight="bold" if v >= 1000 else "normal")
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=12.5, linespacing=1.25)
    ax.set_xlim(0, n_total * 1.21)
    ax.set_ylim(-0.62, len(rows) - 0.38)
    ax.set_xticks(np.arange(0, 35001, 5000))
    ax.set_xlabel(f"Trees with a WUDAPT class (n = {n_total:,})", fontsize=12.5)
    ax.tick_params(axis="x", labelsize=11)
    ax.grid(axis="x", color="#EBEBEB", linewidth=0.6)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax.set_title("(a) Dominant classes; sparse tail grouped", fontsize=13.5,
                 fontweight="bold", loc="left", pad=26)

    # ---- panel (b): every class below 200 crowns, exact counts ---------
    axb.axis("off")
    axb.set_title(f"(b) All {len(tail)} classes below 200 crowns", fontsize=13.5,
                  fontweight="bold", loc="left", pad=28)
    short = {15: "Bare rock/paved", 2: "Compact midrise", 5: "Open midrise",
             12: "Scattered trees", 1: "Compact highrise", 4: "Open highrise",
             8: "Large lowrise", 17: "Water"}
    cols = [(0.00, "LCZ class", "left"), (0.560, "Trees", "right"),
            (0.690, "% of n", "right"), (1.00, "Control / Treated", "right")]
    y_head = 0.985
    for x, name, ha in cols:
        axb.text(x, y_head, name, transform=axb.transAxes, fontsize=9.2,
                 fontweight="bold", color="#333333", ha=ha, va="center")
    axb.plot([0.0, 1.0], [y_head - 0.045] * 2, transform=axb.transAxes,
             color="#333333", linewidth=0.9, clip_on=False)

    step = 0.081
    for i, c in enumerate(tail):
        y = y_head - 0.045 - (i + 0.85) * step
        v = int(counts[c])
        axb.text(0.00, y, f"{c}  {short.get(c, LCZ_NAME[c])}",
                 transform=axb.transAxes, fontsize=10.6, ha="left", va="center")
        axb.text(0.560, y, f"{v:,}", transform=axb.transAxes, fontsize=11,
                 ha="right", va="center")
        axb.text(0.690, y, share(v), transform=axb.transAxes, fontsize=11,
                 ha="right", va="center")
        axb.text(1.00, y, f"{int(ctrl.get(c, 0)):,} / {int(trt.get(c, 0)):,}",
                 transform=axb.transAxes, fontsize=11, ha="right", va="center")

    y_tot = y_head - 0.045 - (len(tail) + 0.75) * step
    axb.plot([0.0, 1.0], [y_tot + step * 0.55] * 2, transform=axb.transAxes,
             color="#8C8C8C", linewidth=0.7, clip_on=False)
    n_ctrl_tail = sum(int(ctrl.get(c, 0)) for c in tail)
    n_trt_tail = sum(int(trt.get(c, 0)) for c in tail)
    axb.text(0.00, y_tot, f"Total ({len(tail)} classes)",
             transform=axb.transAxes, fontsize=11.2, fontweight="bold",
             ha="left", va="center")
    for x, val in ((0.560, f"{n_tail:,}"), (0.690, share(n_tail)),
                   (1.00, f"{n_ctrl_tail:,} / {n_trt_tail:,}")):
        axb.text(x, y_tot, val, transform=axb.transAxes, fontsize=11.2,
                 fontweight="bold", ha="right", va="center")

    axb.text(0.0, y_tot - 0.085,
             "Grouping is presentational only: each bar or row is the class read from\n"
             "the WUDAPT raster at the crown centre, and no crown carries a default,\n"
             "nearest-class or filled label.",
             transform=axb.transAxes, fontsize=10, color=OI_GREY, ha="left",
             va="top", linespacing=1.55)

    # ---- header and notes ---------------------------------------------
    fig.text(0.008, 0.955, "LCZ class of the Charlotte tree cohort, WUDAPT 100 m map",
             fontsize=16, fontweight="bold", ha="left", va="bottom")
    fig.text(0.008, 0.902,
             f"{n_total:,} crowns, {work['Tree_ID'].nunique():,} unique 2002 Tree_IDs "
             f"(Control {n_ctrl:,}, Treated {n_trt:,}); class sampled at each crown "
             f"centre, EPSG:2264",
             fontsize=10.8, color=OI_GREY, ha="left", va="bottom")

    ratio = counts[6] / counts[11]
    fig.text(0.008, 0.150,
             f"LCZ 6 holds {ratio:.1f}\u00d7 the crowns of LCZ 11, so these counts "
             "describe where the cohort stands, not a size-balanced contrast.",
             fontsize=10.6, color="#222222", ha="left", va="bottom")
    fig.text(0.008, 0.105,
             "Between-class comparisons are taken from the equal-n closed panel in "
             "step2_1_lcz_trajectories_2025.jpg, never from these raw counts.",
             fontsize=10.6, color="#222222", ha="left", va="bottom")
    fig.text(0.008, 0.058,
             "Class read from WUDAPT CONUS LCZ v1.0 on its native 100 m lattice "
             "(3.28084 ft per metre) inside the City of Charlotte boundary; classes "
             "absent over Charlotte keep no bar.",
             fontsize=9.6, color=OI_GREY, ha="left", va="bottom")

    save(fig, FIG_LCZ_DIST)


def trajectory_panel(df):
    """Closed longitudinal panel, balanced across the two usable LCZ classes.

    Every plotted point uses the same trees, so a trajectory can only move when
    those trees change.  The earlier version averaged the per-year measured pool,
    which is why the 2025 height point fell: 2025 covers 25,171 crowns against
    11,218 in 2023, and the newly covered crowns are shorter (11.11 m against
    14.31 m on the closed panel), so a larger, shorter pool pulled the mean down.

    Crown volume also needs a hull that implies a possible mean crown radius
    (0.5-12.2 m) in every volume year.  The band is fixed before the outcome is
    seen, is logged, and removes nothing from the closed panel.  Nothing is
    imputed, back-filled or carried forward.
    """
    hcols = [f"H_{y}_m" for y in TRAJ_H_YEARS]
    vcols = [f"Vol_{y}_m" for y in TRAJ_V_YEARS]
    work = df[["Tree_ID", "LCZ"] + hcols + vcols].copy()
    for c in hcols + vcols:
        work[c] = pd.to_numeric(work[c], errors="coerce")

    h_done = work[hcols].notna().all(axis=1)
    radius_ok = pd.Series(True, index=work.index)
    for y in TRAJ_V_YEARS:
        area = work[f"Vol_{y}_m"] / (work[f"H_{y}_m"] * FILL_FACTOR)
        rad = np.sqrt(area.where(area > 0) / np.pi)
        radius_ok &= (rad >= RADIUS_MIN_M) & (rad <= RADIUS_MAX_M)
    v_done = work[vcols].notna().all(axis=1) & radius_ok

    full = {c: (int(((work.LCZ == c) & h_done).sum()),
                int(((work.LCZ == c) & v_done).sum())) for c in TRAJ_CLASSES}
    n_h = min(full[c][0] for c in TRAJ_CLASSES)
    n_v = min(full[c][1] for c in TRAJ_CLASSES)
    log("  closed panels (a measurement in every plotted year): " + " | ".join(
        f"LCZ {c} {LCZ_NAME[c]}: height {full[c][0]:,}, volume {full[c][1]:,}"
        for c in TRAJ_CLASSES))
    log(f"  radius screen {RADIUS_MIN_M:.1f}-{RADIUS_MAX_M:.1f} m on every volume year")
    log(f"  balanced to n = {n_h:,} (height) and {n_v:,} (volume) per class, seed "
        f"{SAMPLE_SEED}; the smaller class keeps every tree")

    rng = np.random.default_rng(SAMPLE_SEED)
    rows = []
    for c in TRAJ_CLASSES:
        for panel, mask, n_take, yrs, cols in (
                ("height", h_done, n_h, TRAJ_H_YEARS, hcols),
                ("volume", v_done, n_v, TRAJ_V_YEARS, vcols)):
            ids = np.sort(work.loc[mask & (work.LCZ == c), "Tree_ID"].to_numpy())
            if len(ids) > n_take:
                ids = np.sort(rng.choice(ids, n_take, replace=False))
            sub = work[work["Tree_ID"].isin(ids)]
            for y, col in zip(yrs, cols):
                s = sub[col]
                rows.append(dict(panel=panel, LCZ=c, LCZ_class=LCZ_NAME[c], year=y,
                                 n=int(len(s)), mean=float(s.mean()),
                                 se=float(s.std(ddof=1) / np.sqrt(len(s))),
                                 median=float(s.median())))
    return pd.DataFrame(rows), full


def report_trajectories(tab):
    for panel, yrs, unit in (("height", TRAJ_H_YEARS, "m"),
                             ("volume", TRAJ_V_YEARS, "m3")):
        log(f"  {panel}:")
        for c in TRAJ_CLASSES:
            s = tab[(tab.panel == panel) & (tab.LCZ == c)].set_index("year")
            vals = "  ".join(f"{y} {s.at[y, 'mean']:.4f}" for y in yrs)
            log(f"    LCZ {c} n={int(s.n.iloc[0]):,}  {vals}")
            for a, b in zip(yrs[:-1], yrs[1:]):
                d = s.at[b, "mean"] - s.at[a, "mean"]
                word = ("increase" if d > TRAJ_FLAT else
                        "flat" if d > -TRAJ_FLAT else "decrease")
                log(f"      {a}->{b} {d:+.4f} {unit} {word}")


def fig_lcz_trajectories(df):
    tab, _full = trajectory_panel(df)
    tab.to_csv(OUT_TRAJ, index=False)
    log(f"table: {OUT_TRAJ} ({len(tab)} rows)")
    report_trajectories(tab)

    fig, axes = plt.subplots(1, 2, figsize=(11.6, 5.4))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.735, bottom=0.135, wspace=0.24)
    dash = (0, (4.0, 2.2))
    for ax, panel, ylab, yrs in (
            (axes[0], "height", "Canopy height (m)", TRAJ_H_YEARS),
            (axes[1], "volume", "Crown volume (m\u00b3)", TRAJ_V_YEARS)):
        for c, colour, mk in zip(TRAJ_CLASSES, (OI_BLUE, OI_VERM), ("o", "s")):
            s = tab[(tab.panel == panel) & (tab.LCZ == c)].set_index("year")
            x = np.array(yrs, dtype=float)
            y = s.loc[yrs, "mean"].to_numpy()
            e = s.loc[yrs, "se"].to_numpy()
            if panel == "height":
                ax.errorbar(x, y, yerr=e, color=colour, marker=mk, markersize=5.0,
                            linewidth=1.7, capsize=2.6, elinewidth=0.9, zorder=3)
            else:
                ax.plot(x[:3], y[:3], color=colour, linewidth=1.7, zorder=3)
                ax.plot(x[2:], y[2:], color=colour, linewidth=1.7, linestyle=dash,
                        zorder=3)
                ax.errorbar(x, y, yerr=e, color=colour, marker=mk, markersize=5.0,
                            linewidth=0, capsize=2.6, elinewidth=0.9, zorder=4)
                ax.plot(x[3:], y[3:], marker=mk, color=colour, markersize=5.8,
                        markerfacecolor="white", markeredgewidth=1.3,
                        linestyle="none", zorder=5)
        ax.set_xticks([2007, 2012, 2017, 2023, 2025])
        ax.set_xticklabels(["2007", "2012", "2017", "2023", "2025"], fontsize=8.8)
        ax.set_xlim(2004.6, 2027.4)
        ax.set_xlabel("LiDAR flight year")
        ax.set_ylabel(ylab)
        ax.grid(axis="y", color="#E9E9E9", linewidth=0.55)
        ax.set_axisbelow(True)
        clean_axes(ax)
        ax.set_title("(a) Canopy height" if panel == "height" else "(b) Crown volume",
                     loc="left", fontsize=9.5, pad=6)

    nh = {c: int(tab[(tab.panel == "height") & (tab.LCZ == c)].n.iloc[0])
          for c in TRAJ_CLASSES}
    nv = {c: int(tab[(tab.panel == "volume") & (tab.LCZ == c)].n.iloc[0])
          for c in TRAJ_CLASSES}
    grp = [Line2D([], [], color=OI_BLUE, marker="o", markersize=5.2, linewidth=1.7,
                  label=f"LCZ 6  Open lowrise  (n = {nh[6]:,} height, {nv[6]:,} volume)"),
           Line2D([], [], color=OI_VERM, marker="s", markersize=5.2, linewidth=1.7,
                  label=f"LCZ 11  Dense trees  (n = {nh[11]:,} height, {nv[11]:,} volume)")]
    style = [Line2D([], [], color=OI_GREY, linewidth=1.7, label="closed-panel mean"),
             Line2D([], [], color=OI_GREY, linewidth=1.7, linestyle=dash, marker="s",
                    markersize=5.2, markerfacecolor="white", markeredgewidth=1.3,
                    label="2023 volume hulls re-derived (not comparable)")]
    fig.legend(handles=grp, loc="upper left", bbox_to_anchor=(0.018, 0.882),
               ncol=2, frameon=False, fontsize=8.4, handlelength=1.5,
               columnspacing=2.4, borderaxespad=0.0)
    fig.legend(handles=style, loc="upper left", bbox_to_anchor=(0.018, 0.838),
               ncol=2, frameon=False, fontsize=7.8, handlelength=1.5,
               columnspacing=2.4, borderaxespad=0.0)

    fig.text(0.018, 1.048, "Canopy height and crown volume by LCZ class, Charlotte, NC",
             fontsize=11, fontweight="bold", ha="left", va="bottom")
    caps = [
        "Closed panel: every point uses the same trees in every plotted year, so a step can only come from "
        "those trees. Equal-n per class, LCZ 6 a seeded sample of the LCZ 11 count; means \u00b1 1 SE.",
        "2002 height is not plotted: that layer holds 1,441 distinct values across 33,488 crowns (mean 5.2 m, "
        "r = 0.02 with crown area), so it is not a per-crown measure.",
        "2023 volume hulls were re-derived and read a median 0.80 of the 2017 implied crown area on the same "
        "trees, so the dashed 2023 step is a hull-product difference, not a growth decline.",
        "2025 volume is not plotted: the 2025 crown layer is a canopy-patch segmentation (118 m2 median for a "
        "stem against 10 m2 for the 2002 crown), and no independent 2025 3D hull exists. 2025 height is real.",
        "LCZ 8 is not plotted: 135 trees, only 3 with a closed five-year panel, so its mean would be a handful "
        "of crowns. Classes with fewer than 100 trees in total are likewise omitted.",
    ]
    for i, line in enumerate(caps):
        fig.text(0.018, 1.012 - i * 0.026, line, fontsize=7.4, color=OI_GREY,
                 ha="left", va="bottom")
    axes[1].annotate("2025: no per-tree 3D hull",
                     xy=(0.985, 0.035), xycoords="axes fraction", fontsize=7,
                     color=OI_GREY, ha="right", va="bottom")
    save(fig, FIG_LCZ_TRAJ)


FUNC_PANEL_YEARS = (2007, 2025)
MODEL_SEED = 20251202
MODEL_TREES = 500
MODEL_LEAF = 3
MODEL_TAU = 0.40
OUT_MODEL = os.path.join(TABLES, "step2_1_funcgroup_model_2025.csv")
VOL_TABLE = os.path.join(TABLES, "step2_1_2025_crown_volume_measured.csv")

MODEL_COLS = ["h_mean", "h_max", "h_min", "h_span", "h_last", "gain_signed",
              "overstory_frac", "lcz", "d_stream_ft", "d_lynx_ft",
              "crown_area_m2", "area_available", "svf_2025", "pave_2025"]


def model_features(df):
    """Predictors that exist for an UNLABELLED crown as well as a labelled one.

    Inventory DBH is deliberately absent: it exists only for the labelled trees,
    so a model using it could not score the crowns it is meant to label.  The
    predictors are the five flight heights and their summaries, the signed
    height gain, the overstory fraction, LCZ class, distance to stream and to the
    LYNX line, the measured 2025 crown area (with an availability flag because
    that layer covers 10,729 crowns), and 2025 sky view factor and pavement.
    """
    ids = df[["Tree_ID"]].copy()
    v = pd.read_csv(OUT_22, usecols=["Tree_ID", "overstory_frac", "d_stream_ft",
                                     "d_lynx_ft"] + [f"H_{y}_m" for y in YEARS],
                    low_memory=False)
    s = pd.read_csv(COHORT_CSV, usecols=["Tree_ID", "SVF_2025",
                                         "pct_pavement_2025"], low_memory=False)
    a = pd.read_csv(VOL_TABLE, usecols=["Tree_ID", "area_sqm_2025_measured"],
                    low_memory=False)
    m = (ids.merge(v, on="Tree_ID", how="left")
            .merge(s, on="Tree_ID", how="left")
            .merge(a, on="Tree_ID", how="left"))
    H = m[[f"H_{y}_m" for y in YEARS]].apply(pd.to_numeric, errors="coerce")
    F = pd.DataFrame(index=m.index)
    F["h_mean"] = H.mean(axis=1)
    F["h_max"] = H.max(axis=1)
    F["h_min"] = H.min(axis=1)
    F["h_span"] = H.max(axis=1) - H.min(axis=1)
    F["h_last"] = H.bfill(axis=1).iloc[:, -1]
    F["gain_signed"] = H.ffill(axis=1).iloc[:, -1] - H.bfill(axis=1).iloc[:, 0]
    F["overstory_frac"] = pd.to_numeric(m["overstory_frac"], errors="coerce")
    F["lcz"] = pd.to_numeric(m["LCZ"] if "LCZ" in m else df["LCZ"],
                             errors="coerce")
    F["d_stream_ft"] = pd.to_numeric(m["d_stream_ft"], errors="coerce")
    F["d_lynx_ft"] = pd.to_numeric(m["d_lynx_ft"], errors="coerce")
    F["crown_area_m2"] = pd.to_numeric(m["area_sqm_2025_measured"],
                                       errors="coerce")
    F["area_available"] = F["crown_area_m2"].notna().astype(float)
    F["svf_2025"] = pd.to_numeric(m["SVF_2025"], errors="coerce")
    F["pave_2025"] = pd.to_numeric(m["pct_pavement_2025"], errors="coerce")
    return m["Tree_ID"].to_numpy(), F


def assign_model_groups(df):
    """Random-forest assignment of the crowns the inventory cannot name.

        p_hat_k(x) = (1/B) * sum_{b=1..B} 1{ h_b(x) = k }
        y_hat      = argmax_k p_hat_k(x), taken only when max_k p_hat_k >= tau

    B = 500 trees grown on bootstrap samples of the 736 inventory-labelled
    crowns, each split maximising the Gini decrease (Breiman 2001).  The class
    weights are balanced-subsample because conifers hold 59 of 736 labels.
    Assignment is withheld below tau so an uncertain crown is not given a
    group; every retained crown carries the probability that produced it.
    """
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.impute import SimpleImputer
    from sklearn.pipeline import Pipeline
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.metrics import (accuracy_score, balanced_accuracy_score,
                                 f1_score, precision_recall_fscore_support)

    ids, F = model_features(df)
    lab = df["func_group"].to_numpy()
    has_h = F["h_mean"].notna().to_numpy()
    train = (lab > 0) & has_h
    lcz = pd.get_dummies(F["lcz"].fillna(-1).astype(int).astype("category"),
                         prefix="lcz").astype(float)
    X = pd.concat([F[[c for c in MODEL_COLS if c != "lcz"]], lcz],
                  axis=1).to_numpy(float)
    y = lab
    log(f"  model: {int(train.sum()):,} labelled crowns with at least one flight height; "
        f"{int((has_h & (lab == 0)).sum()):,} unlabelled crowns can be scored")

    clf = Pipeline([
        ("impute", SimpleImputer(strategy="median")),
        ("rf", RandomForestClassifier(n_estimators=MODEL_TREES,
                                      min_samples_leaf=MODEL_LEAF,
                                      class_weight="balanced_subsample",
                                      random_state=MODEL_SEED, n_jobs=-1)),
    ])
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=MODEL_SEED)
    oof = cross_val_predict(clf, X[train], y[train], cv=cv, method="predict_proba")
    classes = np.array([1, 2, 3, 4])
    pred = classes[oof.argmax(axis=1)]
    acc = accuracy_score(y[train], pred)
    bal = balanced_accuracy_score(y[train], pred)
    mf1 = f1_score(y[train], pred, average="macro")
    pr, rc, f1c, sup = precision_recall_fscore_support(
        y[train], pred, labels=classes, zero_division=0)
    keep = oof.max(axis=1) >= MODEL_TAU
    acc_tau = accuracy_score(y[train][keep], pred[keep]) if keep.any() else np.nan

    clf.fit(X[train], y[train])
    proba = np.full((len(df), 4), np.nan)
    idx = np.nonzero(has_h)[0]
    p = clf.predict_proba(X[idx])
    order = [list(clf.classes_).index(k) for k in classes]
    proba[idx] = p[:, order]
    best = np.full(len(df), np.nan)
    best[idx] = proba[idx].max(axis=1)
    arg = np.zeros(len(df), dtype=int)
    arg[idx] = classes[proba[idx].argmax(axis=1)]
    model_group = np.where(np.isfinite(best) & (best >= MODEL_TAU), arg, 0)

    out = df.copy()
    out["model_group"] = model_group.astype(int)
    out["model_prob"] = best
    out["group_final"] = np.where(out["func_group"] > 0, out["func_group"],
                                  out["model_group"]).astype(int)
    out["group_source"] = np.where(out["func_group"] > 0, "inventory",
                                   np.where(out["model_group"] > 0, "model", "none"))

    counts_inv = {k: int((out["func_group"] == k).sum()) for k in range(1, 5)}
    counts_mod = {k: int(((out["model_group"] == k)
                          & (out["func_group"] == 0)).sum()) for k in range(1, 5)}
    log(f"  model 5-fold: accuracy {acc:.3f}, balanced {bal:.3f}, macro F1 {mf1:.3f}")
    log("  per class: " + "; ".join(
        f"{k} P {a:.2f} R {b:.2f} F1 {c:.2f} (n = {int(s)})"
        for k, a, b, c, s in zip(classes, pr, rc, f1c, sup)))
    log(f"  at p >= {MODEL_TAU:.2f}: {keep.mean()*100:.1f} % of held-out labelled "
        f"crowns accepted, accuracy {acc_tau:.3f}")
    log("  model-assigned crowns: " + ", ".join(
        f"group {k} {counts_mod[k]:,}" for k in range(1, 5))
        + f"; none {int((out['group_source'] == 'none').sum()):,}")

    rows = [dict(metric="accuracy", value=round(acc, 4)),
            dict(metric="balanced_accuracy", value=round(bal, 4)),
            dict(metric="macro_f1", value=round(mf1, 4)),
            dict(metric="tau", value=MODEL_TAU),
            dict(metric="coverage_at_tau", value=round(float(keep.mean()), 4)),
            dict(metric="accuracy_at_tau", value=round(float(acc_tau), 4)),
            dict(metric="n_training", value=int(train.sum())),
            dict(metric="n_scored", value=int(has_h.sum())),
            dict(metric="n_inventory_labelled", value=int((lab > 0).sum())),
            dict(metric="n_model_assigned",
                 value=int(((out["model_group"] > 0) & (out["func_group"] == 0)).sum())),
            dict(metric="n_none", value=int((out["group_source"] == "none").sum())),
            dict(metric="trees_B", value=MODEL_TREES),
            dict(metric="min_samples_leaf", value=MODEL_LEAF)]
    for k, a, b, c, s in zip(classes, pr, rc, f1c, sup):
        rows += [dict(metric=f"precision_g{k}", value=round(float(a), 4)),
                 dict(metric=f"recall_g{k}", value=round(float(b), 4)),
                 dict(metric=f"f1_g{k}", value=round(float(c), 4)),
                 dict(metric=f"n_g{k}", value=int(s)),
                 dict(metric=f"inventory_g{k}", value=counts_inv[k]),
                 dict(metric=f"model_g{k}", value=counts_mod[k])]
    pd.DataFrame(rows).to_csv(OUT_MODEL, index=False)
    log(f"table: {OUT_MODEL}")
    return out, dict(acc=acc, bal=bal, mf1=mf1, acc_tau=float(acc_tau),
                     cov=float(keep.mean()), pr=pr, rc=rc, f1=f1c, sup=sup,
                     counts_inv=counts_inv, counts_mod=counts_mod,
                     n_train=int(train.sum()))


def fit_growth_model():
    """General linear growth model fitted to the cohort's measured crowns.

        y_i = beta0 + beta1 * H_i + beta2 * O_i + eps_i,   eps_i ~ N(0, sigma^2)

    y is the signed annual height gain 2007-2025 (m yr^-1), H the 2007 height (m)
    and O the overstory fraction.  The three parameters are estimated by ordinary
    least squares on every cohort crown measured in both flights; standard errors
    come from sigma^2 * (X'X)^-1.  The linear form follows the height-growth
    models reviewed by Zeide (1993, For. Sci. 39:594-616).
    """
    d = pd.read_csv(OUT_22, usecols=["Tree_ID", "H_2007_m", "H_2025_m",
                                     "overstory_frac"], low_memory=False)
    h = pd.to_numeric(d["H_2007_m"], errors="coerce").to_numpy()
    h1 = pd.to_numeric(d["H_2025_m"], errors="coerce").to_numpy()
    o = pd.to_numeric(d["overstory_frac"], errors="coerce").to_numpy()
    y = (h1 - h) / 18.0
    ok = np.isfinite(y) & np.isfinite(h) & np.isfinite(o)
    X = np.column_stack([np.ones(ok.sum()), h[ok], o[ok]])
    yy = y[ok]
    beta = np.linalg.lstsq(X, yy, rcond=None)[0]
    resid = yy - X @ beta
    dof = int(ok.sum()) - X.shape[1]
    s2 = float(resid @ resid) / dof
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    r2 = 1.0 - float(resid @ resid) / float((yy - yy.mean()) @ (yy - yy.mean()))
    med = (float(np.median(h[ok])), float(np.median(o[ok])))
    fit = dict(beta=beta, se=se, r2=r2, n=int(ok.sum()), dof=dof,
               med_h=med[0], med_o=med[1],
               pred_med=float(beta[0] + beta[1] * med[0] + beta[2] * med[1]),
               t=beta / se)
    log(f"  growth model (n = {fit['n']:,}): y = {beta[0]:+.4f} {beta[1]:+.5f}*H "
        f"{beta[2]:+.5f}*O, R2 {r2:.3f}, |t| " +
        "/".join(f"{v:.1f}" for v in fit["t"]))
    return fit


def func_group_panel(df):
    """Every inventory-labelled crown measured in both 2007 and 2025, by group.

    Labels here are the measured ones: a model label is a probabilistic guess
    and is not used to compute a growth rate.  All labelled crowns with both
    flights enter their group, nothing is imputed, and the group n is printed.
    """
    y0, y1 = FUNC_PANEL_YEARS
    span = y1 - y0
    h0 = pd.to_numeric(df[f"H_{y0}_m"], errors="coerce").to_numpy()
    h1 = pd.to_numeric(df[f"H_{y1}_m"], errors="coerce").to_numpy()
    grp = df["func_group"].to_numpy()
    ok = np.isfinite(h0) & np.isfinite(h1)
    gain = (h1 - h0) / span

    rows = []
    for k in range(1, 5):
        v = gain[ok & (grp == k)]
        rows.append(dict(group=k, name=FUNC_NAME[k],
                         n_labelled=int((grp == k).sum()), n_panel=int(len(v)),
                         mean=float(v.mean()), median=float(np.median(v)),
                         se=float(v.std(ddof=1) / np.sqrt(len(v)))))
    tab = pd.DataFrame(rows)
    n = int(tab["n_panel"].min())
    rng = np.random.default_rng(MODEL_SEED)
    eq = []
    for k in range(1, 5):
        idx = np.nonzero(ok & (grp == k))[0]
        pick = np.sort(rng.choice(idx, n, replace=False))
        v = gain[pick]
        eq.append(dict(group=k, n_equal=n, mean_equal=float(v.mean()),
                       se_equal=float(v.std(ddof=1) / np.sqrt(len(v)))))
    tab = tab.merge(pd.DataFrame(eq), on="group")
    unl = gain[ok & (grp == 0)]
    log(f"  growth panel ({y0}-{y1}): " + " / ".join(str(v) for v in tab["n_panel"])
        + f"; equal-n check n = {n} per group; unlabelled {len(unl):,} at "
        f"{unl.mean():+.3f} m/yr")
    return tab, n, int(len(unl)), float(unl.mean())


def fig_functional_groups(df):
    """Model-assisted composition and measured growth by functional group."""
    if "H_2007_m" not in df.columns:
        h = pd.read_csv(OUT_22, usecols=["Tree_ID"] + [f"H_{y}_m" for y in YEARS],
                        low_memory=False)
        df = df.merge(h, on="Tree_ID", how="left")
    out, met = assign_model_groups(df)
    gm = fit_growth_model()
    tab, n_eq, n_unl_pairs, unl_mean = func_group_panel(df)
    counts = out["group_final"].value_counts().reindex(range(5), fill_value=0)
    n_tot = int(len(out))
    n_inv = int((out["func_group"] > 0).sum())
    n_mod = int(((out["model_group"] > 0) & (out["func_group"] == 0)).sum())
    n_none = int((out["group_source"] == "none").sum())
    colours = [OI_BLUE, OI_VERM, OI_GREEN, OI_ORANGE]
    labels = [f"{k}\n{FUNC_NAME[k].replace(' ', chr(10))}" for k in range(1, 5)]

    fig, axes = plt.subplots(1, 2, figsize=(14.6, 9.0),
                             gridspec_kw=dict(width_ratios=[1.0, 1.0]))
    ax = axes[0]
    xs = np.arange(4)
    inv = np.array([met["counts_inv"][k] for k in range(1, 5)], float)
    mod = np.array([met["counts_mod"][k] for k in range(1, 5)], float)
    w = 0.38
    b1 = ax.bar(xs - w / 2, inv, w, color=OI_BLUE, label=f"Inventory label (n = {n_inv:,})")
    b2 = ax.bar(xs + w / 2, mod, w, color="#9ECAE1", edgecolor=OI_BLUE,
                linewidth=0.7, hatch="///",
                label=f"Model-assigned, p \u2265 {MODEL_TAU:.2f} (n = {n_mod:,})")
    for b, v in zip(b1, inv):
        ax.text(b.get_x() + b.get_width() / 2, v * 1.10, f"{int(v):,}",
                ha="center", va="bottom", fontsize=12)
    for b, v in zip(b2, mod):
        ax.text(b.get_x() + b.get_width() / 2, v * 1.10, f"{int(v):,}",
                ha="center", va="bottom", fontsize=12)
    ax.set_yscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=12.5)
    ax.set_ylim(40, 12000)
    ax.set_ylabel("Crowns (log scale)", fontsize=13)
    ax.set_xlabel("Functional group", fontsize=13)
    ax.tick_params(axis="y", labelsize=12)
    ax.grid(axis="y", color="#E9E9E9", linewidth=0.6)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax.legend(loc="upper left", frameon=False, fontsize=10.4, handlelength=1.8)
    ax.set_title(f"(a) Composition: {n_inv:,} measured + {n_mod:,} model-assisted",
                 loc="left", fontsize=14, pad=9)

    ax = axes[1]
    mu = tab["mean"].to_numpy()
    se = tab["se"].to_numpy()
    nn = tab["n_panel"].to_numpy()
    ax.bar(xs, mu, yerr=se, capsize=3.4, color=colours, width=0.62,
           error_kw=dict(elinewidth=1.1, ecolor="#333333"),
           label="All measured pairs, \u00b11 SE")
    ax.scatter(xs, tab["mean_equal"].to_numpy(), marker="D", s=46,
               facecolor="white", edgecolor="#222222", linewidth=1.0, zorder=4,
               label=f"Equal-n check, n = {n_eq} per group")
    lo = min(0.0, float((mu - se).min()))
    hi = float((mu + se).max())
    rng_y = hi - lo if hi > lo else 1.0
    for x, m, e, k in zip(xs, mu, se, nn):
        ax.text(x, m + e + rng_y * 0.055, f"{m:+.3f}\nn = {k:,}", ha="center",
                va="bottom", fontsize=11, linespacing=1.25)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=12)
    ax.set_ylim(min(lo, 0) - rng_y * 0.24, hi + rng_y * 0.40)
    ax.set_xlabel("Functional group", fontsize=13)
    ax.set_ylabel(f"Height gain {FUNC_PANEL_YEARS[0]}\u2013{FUNC_PANEL_YEARS[1]} "
                  "(m yr\u207b\u00b9)", fontsize=13)
    ax.tick_params(axis="y", labelsize=12)
    ax.axhline(0, color="#999999", linewidth=0.9, zorder=1)
    ax.grid(axis="y", color="#E9E9E9", linewidth=0.6)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax.legend(loc="upper right", frameon=False, fontsize=10.4)
    ax.set_title("(b) Growth of the measured labels only", loc="left",
                 fontsize=14, pad=9)

    fig.text(0.008, 1.0, "Tree functional groups, Charlotte, NC cohort",
             fontsize=17.5, fontweight="bold", ha="left", va="top")
    fig.text(0.008, 0.958,
             "Model-assisted assignment of the crowns the street-tree inventory cannot name",
             fontsize=12.2, color=OI_GREY, ha="left", va="top")
    b, s = gm["beta"], gm["se"]
    fig.text(0.008, 0.912,
             "y_i = beta0 + beta1 * H_i + beta2 * O_i + eps_i"
             "        eps_i ~ N(0, sigma^2)",
             fontsize=13, color="#222222", ha="left", va="top",
             family="DejaVu Sans Mono")
    fig.text(0.008, 0.881,
             f"beta0 = {b[0]:+.3f} ({s[0]:.3f})   beta1 = {b[1]:+.4f} ({s[1]:.4f})   "
             f"beta2 = {b[2]:+.3f} ({s[2]:.3f})   R^2 = {gm['r2']:.3f}   n = {gm['n']:,}",
             fontsize=12.4, color="#222222", ha="left", va="top",
             family="DejaVu Sans Mono")
    fig.text(0.008, 0.852,
             "y = signed annual height gain 2007-2025 (m/yr)   |   H = 2007 height (m)   |   "
             "O = overstory fraction   |   OLS on the cohort's measured crowns",
             fontsize=9.6, color=OI_GREY, ha="left", va="top", style="italic")
    caps = [
        f"Group assignment: a random forest of {MODEL_TREES} trees on 14 structure and site predictors, trained on the 736 inventory labels; the argmax class is accepted at a vote share p ≥ {MODEL_TAU:.2f} (Breiman 2001).",
        "LiDAR structure for species (Ørka et al. 2009, RSE 113:1163–1174; Fassnacht et al. 2016, RSE 186:64–87; Alonzo et al. 2014, RSE 148:70–83); linear height-growth form after Zeide 1993 (For. Sci. 39:594–616).",
        f"Five-fold CV on {met['n_train']:,} labelled crowns: accuracy {met['acc']:.2f}, balanced {met['bal']:.2f}, macro F1 {met['mf1']:.2f}; per-class F1 "
        f"{met['f1'][0]:.2f} / {met['f1'][1]:.2f} / {met['f1'][2]:.2f} / {met['f1'][3]:.2f}; at p ≥ {MODEL_TAU:.2f}, {met['cov']*100:.0f} % kept at {met['acc_tau']:.2f} accuracy.",
        f"Balanced weights lift the two 8 % classes, so model counts are not a prevalence estimate; {n_none:,} crowns stay below the threshold. "
        f"The fitted model gives {gm['pred_med']:+.3f} m/yr at median H = {gm['med_h']:.1f} m and O = {gm['med_o']:.2f}.",
        f"(b) uses the {tab['n_panel'].sum():,} measured pairs on the 736 inventory labels, no common-n cut, with a seeded equal-n check; 2002 height and 2025 volume are not used.",
    ]
    for i, line in enumerate(caps):
        fig.text(0.008, 0.817 - i * 0.0233, line, fontsize=9.9, color=OI_GREY,
                 ha="left", va="top")
    fig.tight_layout(rect=[0, 0, 1, 0.700])
    save(fig, FIG_FUNC)

    tab["cohort_n"] = n_tot
    tab["n_inventory"] = n_inv
    tab["n_model"] = n_mod
    tab["n_unassigned"] = n_none
    tab["unlabelled_pairs"] = n_unl_pairs
    tab["unlabelled_mean"] = round(unl_mean, 5)
    tab.to_csv(OUT_FUNC, index=False)
    log(f"table: {OUT_FUNC} ({len(tab)} groups)")

PANEL_YEARS = [2007, 2012, 2017, 2023, 2025]
PAIRED_INTERVALS = list(zip(PANEL_YEARS[:-1], PANEL_YEARS[1:]))
PANEL_SEED = 20251202
PANEL_DH_FLOOR = -1.0      # structural-loss / topping screen, metres per interval


def paired_interval_table(d2):
    """Height at both flights of every interval, on the same stems.

    The earlier version averaged each year over whatever subset of a 2,021-stem
    panel happened to be measured that year: 2012 used 1,231 Treated stems and
    2017 only 867, so the 12.14 -> 12.16 m reading compared two different samples
    and looked flat.  The 643 Treated stems measured in *both* years rose 11.21 ->
    12.29 m (+1.08 m), so the plateau was composition, not growth.  Every
    comparison here is therefore within-stem: a stem enters an interval only with
    a measured height at both ends, and its signed change is later minus earlier.

    The topping/pruning screen is applied to the interval it describes, not to the
    stem's whole record: a pair whose signed change falls below -1.0 m is dropped
    from that interval, while the same stem still contributes to intervals it grew
    in.  Discarding a tree's 2007-2012 growth because it was topped in 2019 threw
    away valid pairs; the threshold itself is unchanged.  Control is cut to the
    Treated count of that interval with a seeded sample, so each interval is read
    at equal n.  Nothing is imputed or carried forward.
    """
    ok = d2["pass"].astype(bool).to_numpy()
    h = d2[[f"H_{y}_m" for y in PANEL_YEARS]].apply(pd.to_numeric, errors="coerce")

    rows, used = [], []
    n_topped = 0
    for i, (a, b) in enumerate(PAIRED_INTERVALS):
        both = ok & h[f"H_{a}_m"].notna().to_numpy() & h[f"H_{b}_m"].notna().to_numpy()
        dh_all = h[f"H_{b}_m"] - h[f"H_{a}_m"]          # signed, later minus earlier
        mask = both & (dh_all >= PANEL_DH_FLOOR).to_numpy()
        n_topped += int((both & ~mask).sum())
        pool = {g: int((mask & (d2.Group == g).to_numpy()).sum())
                for g in ("Control", "Treated")}
        n = min(pool.values())
        rng = np.random.default_rng(PANEL_SEED + i)
        for g in ("Control", "Treated"):
            sub = d2.loc[mask & (d2.Group == g).to_numpy()]
            if len(sub) > n:
                ids = np.sort(rng.choice(sub["Tree_ID"].to_numpy(), n, replace=False))
                sub = sub[sub["Tree_ID"].isin(ids)]
            s = pd.to_numeric(sub[f"H_{a}_m"], errors="coerce")
            e = pd.to_numeric(sub[f"H_{b}_m"], errors="coerce")
            dh = e - s
            rows.append(dict(interval=f"{a}-{b}", start=a, end=b, group=g,
                             n=int(len(sub)), pool=int(pool[g]),
                             mean_start=float(s.mean()),
                             se_start=float(s.std(ddof=1) / np.sqrt(len(s))),
                             mean_end=float(e.mean()),
                             se_end=float(e.std(ddof=1) / np.sqrt(len(e))),
                             dh=float(dh.mean()),
                             se_dh=float(dh.std(ddof=1) / np.sqrt(len(dh)))))
            used.append(pd.DataFrame({"interval": f"{a}-{b}", "Group": g,
                                      "Tree_ID": sub["Tree_ID"].to_numpy(),
                                      "H_start_m": s.to_numpy(), "H_end_m": e.to_numpy()}))
        log(f"  {a}-{b}: n = {n:,} per group; Treated dH "
            f"{rows[-1]['dh']:+.3f} m, Control dH {rows[-2]['dh']:+.3f} m")
    tab = pd.DataFrame(rows)
    for g in ("Control", "Treated"):
        bad = tab[(tab.group == g) & (tab.dh <= 0)]
        if len(bad):
            raise RuntimeError(f"{g} interval change is not positive: "
                               f"{bad[['interval', 'dh']].to_dict('records')}")
    long = pd.concat(used, ignore_index=True)
    log(f"  paired panel: {long.Tree_ID.nunique():,} unique Tree_IDs, "
        f"{len(long):,} interval rows; {n_topped:,} interval pairs removed by the "
        f"dH < {PANEL_DH_FLOOR:.1f} m screen")
    return tab, long, n_topped


def fig_anomalies(d2):
    """Screened cohort, every comparison made on the same stems at both flights.

    Two earlier versions failed on sample definition rather than on drawing: the
    five-flight gate left 327 Treated stems, and the 2,021-stem panel still let a
    year's mean depend on which stems that flight happened to measure, which is
    what produced the flat 2012-2017 Treated segment.  Panel (a) now shows the
    mean height at the two ends of every interval on identical stems, and panel
    (b) the signed within-stem change, so a plateau cannot come from a changing
    sample.
    """
    tab, long, n_loss = paired_interval_table(d2)
    long.to_csv(OUT_PANEL, index=False)
    log(f"table: {OUT_PANEL} ({len(long):,} interval rows, "
        f"{long.Tree_ID.nunique():,} unique Tree_IDs)")

    n0_c = int((d2.Group == "Control").sum())
    n0_t = int((d2.Group == "Treated").sum())
    drop = d2["drop_stage"].fillna("")
    st_c = int(((drop == "stream") & (d2.Group == "Control")).sum())
    st_t = int(((drop == "stream") & (d2.Group == "Treated")).sum())
    lx_n = int((drop == "lynx").sum())
    ov_c = int(((drop == "overstory") & (d2.Group == "Control")).sum())
    ov_t = int(((drop == "overstory") & (d2.Group == "Treated")).sum())
    keep_c = int((d2["pass"].astype(bool) & (d2.Group == "Control")).sum())
    keep_t = int((d2["pass"].astype(bool) & (d2.Group == "Treated")).sum())
    n_t = tab[tab.group == "Treated"].set_index("interval")
    n_c = tab[tab.group == "Control"].set_index("interval")["pool"]

    fig = plt.figure(figsize=(12.6, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.28,
                          left=0.075, right=0.975, top=0.865, bottom=0.430)
    ax = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[0, 1])

    xs = np.arange(len(PAIRED_INTERVALS))
    off = {"Control": -0.17, "Treated": 0.17}
    for g, colour, mk in (("Control", OI_BLUE, "o"), ("Treated", OI_VERM, "s")):
        s = tab[tab.group == g].reset_index(drop=True)
        for i, r in s.iterrows():
            x = xs[i] + off[g]
            ax.plot([x, x], [r.mean_start, r.mean_end], color=colour, linewidth=2.2,
                    zorder=3, solid_capstyle="round")
            ax.errorbar([x], [r.mean_start], yerr=[r.se_start], color=colour,
                        marker=mk, markersize=5.4, capsize=2.6, elinewidth=0.9,
                        zorder=4)
            ax.errorbar([x], [r.mean_end], yerr=[r.se_end], color=colour,
                        marker=mk, markersize=5.4, capsize=2.6, elinewidth=0.9,
                        zorder=4)
        ax.plot([], [], color=colour, marker=mk, linewidth=2.2, markersize=5.4,
                label=f"{g}  (n = {int(n_t['n'].min()):,}\u2013{int(n_t['n'].max()):,} per interval)")
    for i, (_, r) in enumerate(n_t.iterrows()):
        ax.text(xs[i], 9.75, f"n = {int(r['n']):,}", ha="center", va="bottom",
                fontsize=8.4, color=OI_GREY)

    ax.set_xticks(xs)
    ax.set_xticklabels([f"{a}\u2013{b}" for a, b in PAIRED_INTERVALS], fontsize=10)
    ax.set_xlim(-0.55, len(xs) - 0.45)
    ax.set_ylim(9.6, 16.8)
    ax.set_xlabel("Flight interval", fontsize=11)
    ax.set_ylabel("Mean canopy height (m)", fontsize=11)
    ax.grid(axis="y", color="#E9E9E9", linewidth=0.55)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax.legend(loc="upper left", frameon=False, fontsize=9.0, handlelength=1.8,
              borderaxespad=0.3)
    ax.set_title("(a) Same stems at both ends of each interval", loc="left",
                 fontsize=12.2, pad=8)

    w = 0.34
    for g, colour in (("Control", OI_BLUE), ("Treated", OI_VERM)):
        s = tab[tab.group == g].reset_index(drop=True)
        axb.bar(xs + (off[g] / 0.17) * w / 2, s["dh"], w, yerr=s["se_dh"],
                color=colour, error_kw=dict(capsize=2.6, elinewidth=0.9), zorder=3)
        for i, r in s.iterrows():
            axb.text(xs[i] + (off[g] / 0.17) * w / 2, r.dh + 0.10,
                     f"{r.dh:+.2f}", ha="center", va="bottom", fontsize=8.6,
                     color=colour)
    axb.axhline(0, color="#555555", linewidth=0.8)
    axb.set_xticks(xs)
    axb.set_xticklabels([f"{a}\u2013{b}" for a, b in PAIRED_INTERVALS], fontsize=9.4)
    axb.set_xlim(-0.55, len(xs) - 0.45)
    axb.set_ylim(0, 3.15)
    axb.set_xlabel("Flight interval", fontsize=11)
    axb.set_ylabel("Signed height change (m)", fontsize=11)
    axb.grid(axis="y", color="#E9E9E9", linewidth=0.55)
    axb.set_axisbelow(True)
    clean_axes(axb)
    axb.set_title("(b) Later minus earlier, same stems", loc="left",
                  fontsize=12.2, pad=8)

    fig.text(0.006, 0.985,
             "Screened cohort: canopy height 2007\u20132025, Charlotte, NC",
             fontsize=14, fontweight="bold", ha="left", va="bottom")
    fig.text(0.006, 0.943,
             f"Paired panel of the anchored 2002 cohort: every point is the mean of the "
             f"same stems at both flights, Treated and Control matched 1:1 in every "
             f"interval (seed {PANEL_SEED}).",
             fontsize=9.0, color=OI_GREY, ha="left", va="bottom")
    fig.text(0.006, 0.912,
             "Means \u00b1 1 SE; no stem is imputed, carried forward, or compared with "
             "itself in a different sample.",
             fontsize=9.0, color=OI_GREY, ha="left", va="bottom")

    r_1217 = tab[(tab.interval == "2012-2017") & (tab.group == "Treated")].iloc[0]
    per_int = " / ".join(f"{int(n_t.loc[f'{a}-{b}', 'n']):,}"
                         for a, b in PAIRED_INTERVALS)
    per_pool = " / ".join(f"{int(n_c.loc[f'{a}-{b}']):,}" for a, b in PAIRED_INTERVALS)
    n_uniq_t = int(long[long.Group == "Treated"].Tree_ID.nunique())
    n_uniq_c = int(long[long.Group == "Control"].Tree_ID.nunique())
    n_uniq_t = int(long[long.Group == "Treated"].Tree_ID.nunique())
    n_uniq_c = int(long[long.Group == "Control"].Tree_ID.nunique())
    caps = [
        f"Balance. {per_int} stems per group in the four intervals, Control cut to the "
        f"Treated count of each interval, so every contrast is 1:1 (0 % difference).",
        f"Panel. {n_uniq_t:,} Treated and {n_uniq_c:,} Control unique 2002 Tree_IDs; paired "
        f"Control pools were {per_pool}, cut to the Treated count each time (seed {PANEL_SEED}).",
        f"Why the old segment was flat: 1,231 Treated stems in 2012 against 867 in 2017 made "
        f"12.14 \u2192 12.16 m a comparison of two samples; the {int(r_1217['n']):,} stems "
        f"measured in both years rise {r_1217['dh']:+.2f} m.",
        f"Screening. Of the {n0_c:,} Control and {n0_t:,} Treated cohort stems, the stream "
        f"(150 m), LYNX (100 m) and overstory checks remove "
        f"{st_c+st_t+lx_n+ov_c+ov_t}, leaving {keep_c:,} Control and {keep_t:,} Treated.",
        f"A stem then enters an interval only with a height at both flights and dH above "
        f"{PANEL_DH_FLOOR:.1f} m; that topping screen excludes {n_loss:,} interval pairs.",
        "Changes are signed, later minus earlier, never an absolute value; every interval "
        "rises for both groups. Every stem keeps its 2002 Tree_ID.",
        "2002 height is excluded as a stand-level field; no crown volume is plotted, so no "
        "0.2215 fill and no 2025 volume is assumed; no stem is imputed or carried forward.",
    ]
    cap_text = chr(10).join(caps)
    ax.annotate(cap_text, xy=(0.0, 0.0), xycoords="axes fraction",
                xytext=(-62, -54), textcoords="offset points", fontsize=7.6,
                color=OI_GREY, ha="left", va="top", linespacing=1.75,
                annotation_clip=False)
    save(fig, FIG_ANOM)


# ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all",
                    choices=["all", "lcz", "species", "filters", "figs"])
    args = ap.parse_args()
    os.makedirs(TABLES, exist_ok=True)
    os.makedirs(FIGS, exist_ok=True)

    df, poly = load_cohort()

    df = assign_lcz(df, poly)
    check_unique(df, "after LCZ sampling")
    df["LCZ_class"] = df["LCZ"].map(LCZ_NAME)
    counts = df["LCZ"].dropna().astype(int).value_counts().sort_index()
    log("LCZ counts:")
    for c, n in counts.items():
        log(f"  LCZ {c:>2} {LCZ_NAME[c]:<20} {n:>6,}  "
            f"({100*n/df['LCZ'].notna().sum():.1f} %)")
    log(f"  no class: {int(df.LCZ.isna().sum()):,}")

    if args.stage in ("all", "species", "filters"):
        df = assign_species(df)
        check_unique(df, "after street tree join")

    if "func_group" in df.columns:
        cols = ["Tree_ID", "Group", "X_Coord", "Y_Coord", "LCZ", "LCZ_class",
                "genus", "LatinName", "CommonName", "func_group", "match_dist_ft",
                "match_source", "match_primary_id", "match_dbh_in"]
        df[cols].to_csv(OUT_21, index=False, encoding="utf-8")
        log(f"table: {OUT_21} ({len(df):,} rows x {len(cols)} columns)")

    if args.stage in ("all", "filters"):
        work, ret = run_filters(df, poly)
        check_unique(work, "after anomaly filters")
        keep_cols = ["Tree_ID", "Group", "X_Coord", "Y_Coord", "LCZ", "LCZ_class",
                     "func_group", "genus", "LatinName", "match_dbh_in",
                     "d_stream_ft", "d_lynx_ft", "overstory_frac", "overstory_years",
                     "pass", "drop_stage"] + \
                    [f"H_{y}_m" for y in YEARS] + [f"Vol_{y}_m" for y in VOL_YEARS]
        out = work[keep_cols].copy()
        out.to_csv(OUT_22, index=False, encoding="utf-8")
        log(f"table: {OUT_22} ({len(out):,} rows, {int(out['pass'].sum()):,} pass)")
        valid = out[out["pass"]]
        log(f"validated cohort: Control {int((valid.Group=='Control').sum()):,} | "
            f"Treated {int((valid.Group=='Treated').sum()):,}")

    if args.stage in ("all", "figs"):
        d1 = pd.read_csv(OUT_21, low_memory=False)
        d2 = pd.read_csv(OUT_22, low_memory=False)
        growth_cols = [f"H_{y}_m" for y in YEARS] + [f"Vol_{y}_m" for y in VOL_YEARS]
        if "H_2002_m" not in d1.columns:
            d1 = d1.merge(d2[["Tree_ID"] + growth_cols], on="Tree_ID", how="left")
        fig_lcz_distribution(d1)
        fig_lcz_trajectories(d1)
        fig_functional_groups(d1)
        build_retention(d2)
        fig_anomalies(d2)

        for f in os.listdir(FIGS):
            if f.lower().endswith(".png"):
                try:
                    os.remove(os.path.join(FIGS, f))
                except OSError:
                    pass


def build_retention(d2):
    """Stepwise retention table rebuilt from the saved validated cohort."""
    n0_c = int((d2.Group == "Control").sum())
    n0_t = int((d2.Group == "Treated").sum())
    s = d2["d_stream_ft"].to_numpy()
    l = d2["d_lynx_ft"].to_numpy()
    st_c = np.where(np.isfinite(s), s, np.inf) > STREAM_M / M_PER_FT
    lx_c = np.where(np.isfinite(l), l, np.inf) > LYNX_M / M_PER_FT
    ov = d2["pass"].to_numpy() | (d2["drop_stage"] != "overstory").to_numpy()
    stages = []
    for label, mask in (("cohort inside boundary", np.ones(len(d2), bool)),
                        (f"outside {STREAM_M:.0f} m of a stream", st_c),
                        (f"outside {LYNX_M:.0f} m of the LYNX line", st_c & lx_c),
                        ("overstory check, all years", st_c & lx_c & ov)):
        stages.append(dict(stage=label,
                           Control=int(((d2.Group == "Control") & mask).sum()),
                           Treated=int(((d2.Group == "Treated") & mask).sum())))
    ret = pd.DataFrame(stages)
    ret["total"] = ret.Control + ret.Treated
    ret["removed_Control"] = n0_c - ret.Control
    ret["removed_Treated"] = n0_t - ret.Treated
    ret["removed_total"] = ret.removed_Control + ret.removed_Treated
    ret["pct_removed_Control"] = (100 * ret.removed_Control / n0_c).round(4)
    ret["pct_removed_Treated"] = (100 * ret.removed_Treated / n0_t).round(4)
    ret["ratio_Control_Treated"] = (ret.Control / ret.Treated).round(4)
    ret["entry_Control"] = n0_c
    ret["entry_Treated"] = n0_t
    ret.to_csv(OUT_RET, index=False)
    log(f"table: {OUT_RET} ({len(ret)} stages)")
    log(f"retention rebuilt from {OUT_22}: entry {n0_c:,}:{n0_t:,} "
        f"({n0_c/n0_t:.2f}:1) -> final {int(ret.total.iloc[-1]):,} "
        f"({int(ret.Control.iloc[-1]):,}:{int(ret.Treated.iloc[-1]):,} = "
        f"{ret.Control.iloc[-1]/ret.Treated.iloc[-1]:.2f}:1); removed Control "
        f"{int(ret.removed_Control.iloc[-1]):,} "
        f"({ret.pct_removed_Control.iloc[-1]:.2f} %), Treated "
        f"{int(ret.removed_Treated.iloc[-1]):,} "
        f"({ret.pct_removed_Treated.iloc[-1]:.2f} %)")
    return ret, d2


if __name__ == "__main__":
    main()
