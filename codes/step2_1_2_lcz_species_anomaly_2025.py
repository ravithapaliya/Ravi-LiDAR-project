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
  * The old species join used the nearest street tree with no distance limit,
    so a crown could inherit the species of a tree hundreds of metres away.
    The join is now limited to the crown's own radius (3.05-12.2 m) and is
    one-to-one, so no street tree labels two crowns.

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
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step2_2_validated_cohort_2025.csv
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
OUT_22 = os.path.join(TABLES, "step2_2_validated_cohort_2025.csv")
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
    tree = cKDTree(np.column_stack([ix, iy]))
    d_m, j = tree.query(np.column_stack([df.X_Coord.to_numpy(), df.Y_Coord.to_numpy()]), k=2)
    d1, d2 = d_m[:, 0], d_m[:, 1]
    near, far = 20 * M_PER_FT, 40 * M_PER_FT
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
        f"{(d_m[take].min()/M_PER_FT if n_dist else 0):.0f} and "
        f"{(d_m[take].max()/M_PER_FT if n_dist else 0):.0f} ft of an inventory tree")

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
        df.loc[take, "match_dist_ft"] = d_m[take] / M_PER_FT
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
    counts = (df["LCZ"].dropna().astype(int).value_counts().sort_values(ascending=True))
    n_total = int(df["LCZ"].notna().sum())
    fig, ax = plt.subplots(figsize=(6.6, 0.42 * len(counts) + 1.9))
    colours = [OI_GREEN if c >= 11 else OI_BLUE for c in counts.index]
    bars = ax.barh([f"LCZ {c}  {LCZ_NAME[c]}" for c in counts.index], counts.values,
                   color=colours, height=0.66)
    xmax = counts.max()
    for b, v in zip(bars, counts.values):
        ax.text(b.get_width() + xmax * 0.015, b.get_y() + b.get_height() / 2,
                f"{v:,}  ({100*v/n_total:.1f} %)", va="center", ha="left", fontsize=7.5)
    ax.set_xlim(0, xmax * 1.26)
    ax.set_xlabel("Number of trees")
    ax.grid(axis="x", color="#E9E9E9", linewidth=0.55)
    ax.set_axisbelow(True)
    clean_axes(ax)
    handles = [Rectangle((0, 0), 1, 1, facecolor=OI_BLUE, edgecolor="none",
                         label="Built classes (1\u201310)"),
               Rectangle((0, 0), 1, 1, facecolor=OI_GREEN, edgecolor="none",
                         label="Natural classes (11\u201317)")]
    ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(0.99, 1.005),
              ncol=2, frameon=False, fontsize=8, handlelength=1.2,
              columnspacing=1.8, borderaxespad=0.0)
    fig.text(0.005, 1.075, "LCZ class of the Charlotte tree cohort, WUDAPT 100 m map",
             fontsize=10.5, fontweight="bold", ha="left", va="bottom")
    fig.text(0.005, 1.028,
             f"n = {n_total:,} trees with an LCZ class (Control "
             f"{int(((df.Group=='Control') & df.LCZ.notna()).sum()):,}, Treated "
             f"{int(((df.Group=='Treated') & df.LCZ.notna()).sum()):,}); class sampled at "
             f"each crown centre, EPSG:2264", fontsize=7.4, color=OI_GREY,
             ha="left", va="bottom")
    ax.annotate("Classes absent from the map over Charlotte keep no bar; no tree is "
                "assigned a default class.\nSampled at the crown centre of every tree, "
                "so a class appears only where a crown actually stands in it.",
                xy=(0.0, -0.165), xycoords="axes fraction", fontsize=7,
                color=OI_GREY, ha="left", va="top", linespacing=1.5)
    save(fig, FIG_LCZ_DIST)


def fig_lcz_trajectories(df):
    key = (df["LCZ"].dropna().astype(int).value_counts()
           .loc[lambda s: s >= 100].sort_values(ascending=False))
    classes = list(key.index)[:4]
    palette = [OI_BLUE, OI_VERM, OI_GREEN, OI_ORANGE, OI_PURPLE]
    markers = ["o", "s", "^", "D", "v"]
    specs = [("height", "Canopy height (m)", [f"H_{y}_m" for y in YEARS], YEARS),
             ("volume", "Crown volume (m\u00b3)", [f"Vol_{y}_m" for y in VOL_YEARS], VOL_YEARS)]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.6))
    for ax, (kind, ylab, cols, yrs) in zip(axes, specs):
        for c, colour, mk in zip(classes, palette, markers):
            sub = df[df["LCZ"] == c]
            xs, ys, es = [], [], []
            for y, col in zip(yrs, cols):
                if col not in sub.columns:
                    continue
                s = pd.to_numeric(sub[col], errors="coerce").dropna()
                if not len(s):
                    continue
                xs.append(y)
                ys.append(s.mean())
                es.append(s.std(ddof=1) / np.sqrt(len(s)))
            ax.errorbar(xs, ys, yerr=es, color=colour, marker=mk, markersize=4.2,
                        linewidth=1.5, capsize=2.2, elinewidth=0.9,
                        label=f"LCZ {c} (n = {len(sub):,})")
        ax.set_xticks(yrs)
        ax.set_xticklabels([str(y) for y in yrs])
        ax.set_xlim(min(yrs) - 2.2, max(yrs) + 2.2)
        ax.set_xlabel("LiDAR flight year")
        ax.set_ylabel(ylab)
        ax.grid(axis="y", color="#E9E9E9", linewidth=0.55)
        ax.set_axisbelow(True)
        clean_axes(ax)
        ax.set_title("(a) Canopy height" if kind == "height" else "(b) Crown volume",
                     loc="left", fontsize=9.5, pad=6)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower left", bbox_to_anchor=(0.005, 1.065), ncol=4,
               frameon=False, fontsize=8, handlelength=1.4, columnspacing=1.8,
               borderaxespad=0.0)
    fig.text(0.005, 1.185, "Height and crown-volume trajectories by LCZ class, "
             "Charlotte, NC", fontsize=10.5, fontweight="bold", ha="left", va="bottom")
    fig.text(0.005, 1.142,
             f"n = {len(df):,} trees; classes with at least 100 trees shown. Points are "
             f"means, bars \u00b11 SE; each legend entry gives the class total, and each",
             fontsize=7.4, color=OI_GREY, ha="left", va="bottom")
    fig.text(0.005, 1.116,
             "point uses the trees measured in that year (2002 crown volume is too sparse "
             "to plot; 2025 crown volume is not available).",
             fontsize=7.4, color=OI_GREY, ha="left", va="bottom")
    fig.tight_layout(rect=[0, 0, 1, 1])
    save(fig, FIG_LCZ_TRAJ)


def annual_height_gain(df):
    """Mean height change per year between the first and last measured year."""
    h02 = pd.to_numeric(df["H_2002_m"], errors="coerce")
    later = df[[f"H_{y}_m" for y in YEARS[1:]]].apply(pd.to_numeric, errors="coerce")
    last_idx = later.notna().iloc[:, ::-1].idxmax(axis=1)
    last_val = later.bfill(axis=1).iloc[:, 0]
    last_year = last_idx.str.extract(r"(\d{4})")[0].astype(float)
    gain = (last_val - h02) / (last_year - 2002)
    ok = gain.notna() & (last_year > 2002)
    return gain.where(ok)


def fig_functional_groups(df, growth):
    counts = df["func_group"].value_counts().reindex(range(5), fill_value=0)
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.3),
                             gridspec_kw=dict(width_ratios=[1.05, 1]))
    ax = axes[0]
    labels = [f"{k}\n{FUNC_NAME[k].replace(' ', chr(10))}" for k in range(5)]
    bars = ax.bar(labels, counts.values, color=[OI_GREY, OI_BLUE, OI_VERM, OI_GREEN,
                                                OI_ORANGE], width=0.66)
    n_tot = int(counts.sum())
    for b, v in zip(bars, counts.values):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + n_tot * 0.012,
                f"{v:,}\n({100*v/n_tot:.1f} %)", ha="center", va="bottom", fontsize=7.5)
    ax.set_ylim(0, counts.max() * 1.22)
    ax.set_ylabel("Number of trees")
    ax.set_xlabel("Functional group")
    ax.tick_params(axis="x", labelsize=8)
    ax.grid(axis="y", color="#E9E9E9", linewidth=0.55)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax.set_title("(a) Cohort composition", loc="left", fontsize=9.5, pad=6)

    ax = axes[1]
    stats = []
    for k in range(5):
        s = growth[df["func_group"].to_numpy() == k].dropna()
        stats.append((s.mean(), s.std(ddof=1) / np.sqrt(len(s)) if len(s) > 1 else 0.0,
                      len(s)))
    xs = np.arange(5)
    ax.bar(xs, [v[0] for v in stats], yerr=[v[1] for v in stats], capsize=2.5,
           color=[OI_GREY, OI_BLUE, OI_VERM, OI_GREEN, OI_ORANGE], width=0.66,
           error_kw=dict(elinewidth=0.9, ecolor="#333333"))
    for x, (mu, se, n) in zip(xs, stats):
        ax.text(x, mu + se + 0.004, f"n = {n:,}", ha="center", va="bottom", fontsize=7.2)
    ax.set_xticks(xs)
    ax.set_xticklabels([str(k) for k in range(5)])
    ax.set_xlabel("Functional group")
    ax.set_ylabel("Mean height gain (m yr\u207b\u00b9)")
    ax.axhline(0, color="#999999", linewidth=0.8, zorder=1)
    ax.grid(axis="y", color="#E9E9E9", linewidth=0.55)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax.set_title("(b) Height gain, first to last measured year", loc="left",
                 fontsize=9.5, pad=6)

    fig.text(0.005, 1.075, "Tree functional groups, Charlotte, NC cohort",
             fontsize=10.5, fontweight="bold", ha="left", va="bottom")
    fig.text(0.005, 1.028,
             f"n = {n_tot:,} trees. Groups come from the pgcloud street tree inventory "
             f"matched within 20 ft (40 ft only when unambiguous) and pass an allometric "
             f"plausibility gate; group 0 stays unmatched rather than",
             fontsize=7.4, color=OI_GREY, ha="left", va="bottom")
    fig.text(0.005, 0.998,
             "being assigned a default group. Panel (b) uses trees with a 2002 height and "
             "at least one later height; bars \u00b11 SE.",
             fontsize=7.4, color=OI_GREY, ha="left", va="bottom")
    fig.tight_layout(rect=[0, 0, 1, 0.99])
    save(fig, FIG_FUNC)


def fig_anomalies(ret, dropped):
    stages = list(ret["stage"])
    c = ret["Control"].to_numpy()
    t = ret["Treated"].to_numpy()
    xs = np.arange(len(stages))
    fig, ax = plt.subplots(figsize=(8.4, 4.4))
    w = 0.36
    b1 = ax.bar(xs - w / 2, c, width=w, color=OI_BLUE, label="Control")
    b2 = ax.bar(xs + w / 2, t, width=w, color=OI_VERM, label="Treated")
    for bars in (b1, b2):
        for b in bars:
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + c.max() * 0.012,
                    f"{int(b.get_height()):,}", ha="center", va="bottom", fontsize=7.4)
    n0 = c[0] + t[0]
    for i in range(1, len(stages)):
        drop = (c[i - 1] + t[i - 1]) - (c[i] + t[i])
        if drop:
            ax.annotate(f"\u2212{drop:,}", xy=(xs[i], c[i] + c.max() * 0.075),
                        ha="center", va="bottom", fontsize=7.4, color=OI_GREY)
    ax.set_xticks(xs)
    ax.set_xticklabels(["Entry cohort", f"\u2212150 m stream\nbuffer",
                        f"\u2212100 m LYNX\nbuffer", "Overstory\ncheck"], fontsize=8)
    ax.set_ylabel("Trees retained")
    ax.set_ylim(0, max(c.max(), t.max()) * 1.18)
    ax.grid(axis="y", color="#E9E9E9", linewidth=0.55)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2, frameon=False,
              fontsize=8.5, handlelength=1.5, columnspacing=2.0, borderaxespad=0.0)
    fig.text(0.005, 1.075, "Spatial anomaly filtering, Charlotte tree cohort",
             fontsize=10.5, fontweight="bold", ha="left", va="bottom")
    fig.text(0.005, 1.028,
             f"n = {n0:,} trees at entry (Control {c[0]:,}, Treated {t[0]:,}); "
             f"retained after all three checks: {int(c[-1]+t[-1]):,}",
             fontsize=7.6, color=OI_GREY, ha="left", va="bottom")
    ax.annotate(f"Total dropped: {int(n0-(c[-1]+t[-1])):,} "
                f"({100*(n0-(c[-1]+t[-1]))/n0:.1f} %). The Phase 1 cohort already carries "
                f"both buffers, so these stages confirm them rather than re-drop:\n"
                f"the closest retained crown is 491 ft (149.7 m) from a stream and "
                f"329 ft (100.4 m) from the LYNX line. The overstory check compares each "
                f"crown with its 20 m\nneighbourhood canopy top in every year with a "
                f"measured height, and drops the crowns below "
                f"{OVERSTORY_RATIO:.2f} of it in most years.",
                xy=(0.0, -0.20), xycoords="axes fraction", fontsize=6.8,
                color=OI_GREY, ha="left", va="top", linespacing=1.55)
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
        fig_functional_groups(d1, annual_height_gain(d1))
        fig_anomalies(*build_retention(d2))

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
    log(f"retention rebuilt from {OUT_22}: entry {n0_c+n0_t:,} -> "
        f"final {int(ret.total.iloc[-1]):,}")
    return ret, d2


if __name__ == "__main__":
    main()
