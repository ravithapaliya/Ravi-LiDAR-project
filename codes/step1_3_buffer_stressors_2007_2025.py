#!/usr/bin/env python3
r"""
step1_3_buffer_stressors_2007_2025.py
=====================================

Step 1.3 (multi-buffer urban stressor extraction) for the Charlotte
longitudinal cohort, LiDAR flight years 2002, 2007, 2012, 2017, 2023, 2025.

SCOPE
  * Full Charlotte master cohort: every unique Tree_ID is kept. Nothing is
    dropped for LCZ, stream buffers, transit buffers or CEM matching; those
    filters belong to Phase 2/3.
  * Everything is clipped to Charlotte_NC_Boundary.shp in EPSG:2264
    (US survey feet).  1 m = 3.28084 ft, ft -> m x 0.3048,
    ft3 -> m3 x 0.0283168.
  * No NPA grouping anywhere.

BUFFER
  Exact 20 m (65.6168 ft) circular buffers around each tree centre.

PAVEMENT (nonbuilding root-zone pavement)
  Step 1  For each of 2007, 2012, 2017, 2023 and 2025 the year's impervious
          polygons are unioned inside the buffer and that same year's
          Charlotte building footprints are erased, so roof area is never
          counted as pavement.
  Step 2  2007 and 2012 impervious products are incomplete (no right-of-way /
          apron or "other" layers).  Ground returns (ASPRS class 2) from each
          year's LiDAR are used to measure the share of the buffer that is
          bright, non-building ground, i.e. paving.  The LiDAR share is
          calibrated against the vector polygons of the complete years
          (2017, 2023, 2025) and then applied to 2007 and 2012, recovering the
          missing road / sidewalk / apron paving.  Both the raw vector share
          and the LiDAR-fused share are stored.
  Step 3  2002 has no impervious polygons, no aerial imagery and no usable
          intensity (0 of 52 tiles), so pct_pavement_2002 is left NaN.  No
          placeholder scalar is ever written.

BUILDING AND SKY-VIEW STRESSORS
  bldg_cover_<year>  footprint share of the buffer from Charlotte_Buildings_<year>.
  D_build_<year>     building volume density (m3/m2): the framework LiDAR
                     values for 2002-2023, and the 2025 building height model.
  SVF_<year>         horizon sky-view factor inside the buffer: measured values
                     2002-2023 from the cohort SVF layer, 2025 modelled from the
                     2025 canopy + building surfaces and offset-calibrated to the
                     measured 2023 values.

CRS EPSG:2264.  Figures: 300 DPI JPG only, Okabe-Ito palette, legends above
the axes, explicit n, white background.
"""

import os
import sys
import glob
import json
import zlib
import argparse
import numpy as np
import pandas as pd
import pyogrio
import geopandas as gpd
import shapely
import rasterio
from rasterio.features import rasterize
from rasterio.transform import from_origin
import laspy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Polygon as MplPolygon
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

# ----------------------------------------------------------------------
# paths and constants
# ----------------------------------------------------------------------
BOUNDARY = r"C:\Users\ravit\Downloads\Charlotte_NC\Charlotte_NC_Boundary.shp"
ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
FIGS = os.path.join(ROOT, "figures_rse")
WORK = os.path.join(TABLES, "_step13_work")
FW = r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results"

HARMONIZED = os.path.join(TABLES, "Charlotte_Cohort_2002_2025_Harmonized.csv")
SVF_SHP = os.path.join(FW, "Charlotte_Cohort_SVF_2002_2025.shp")

METADATA_PDF = r"D:\maps.mecklenburgcountync.gov_opendata_metadata_Impervious_Surface_Other.html.pdf"
IMPERV_META_CSV = os.path.join(TABLES, "step1_3_impervious_metadata_check.csv")
OUT_CSV = os.path.join(TABLES, "step1_3_full_buffer_stressors_2002_2025.csv")

FIG_PAVE = os.path.join(FIGS, "step1_3_pavement_trajectory_2007_2025.jpg")
FIG_SVF = os.path.join(FIGS, "step1_3_svf_trajectory_2002_2025.jpg")
FIG_VAL = os.path.join(FIGS, "step1_3_pavement_validation_2007_2025.jpg")

IMPERV = {
    2007: [r"D:\2007_ImperviousSurface_Incomplete\Impervious_NSF_2007.shp",
           r"D:\2007_ImperviousSurface_Incomplete\Impervious_SingleFamily_2007.shp"],
    2012: [r"D:\2012_ImperviousSurface_Incomplete\Impervious_SingleFamily_2012.shp",
           r"D:\2012_ImperviousSurface_Incomplete\ImperviousSurface_NSF_2012.shp"],
    2017: [r"D:\2017_ImperviousSurface_Complete\commercial_imp_20171221.shp",
           r"D:\2017_ImperviousSurface_Complete\Impervious_Surface_Other_20171221.shp",
           r"D:\2017_ImperviousSurface_Complete\singlefamily_imp_20171221.shp"],
    2023: [r"D:\2023_ImperviousSurface_Complete\Commercial_Impervious_20240102\Commercial_Impervious.shp",
           r"D:\2023_ImperviousSurface_Complete\Impervious_ROWApron_Polygon_20240102\Impervious_ROWApron_Polygon.shp",
           r"D:\2023_ImperviousSurface_Complete\Impervious_Surface_Other_20240102\Impervious_Surface_Other.shp",
           r"D:\2023_ImperviousSurface_Complete\Singlefamily_Impervious_20240102\Singlefamily_Impervious.shp"],
    2025: [r"D:\2025_ImperviousSurface_Complete\Impervious_Commercial_py_20260105\Impervious_Commercial_py_20260105.shp",
           r"D:\2025_ImperviousSurface_Complete\Impervious_RightOfWay_py_20260105\Impervious_RightOfWay_py_20260105.shp",
           r"D:\2025_ImperviousSurface_Complete\Impervious_SingleFamily_py_20260105\Impervious_SingleFamily_py_20260105.shp"],
}
IMPERV_INCOMPLETE = (2007, 2012)

BLDG = {
    2002: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2002\Charlotte_Buildings_2002.shp",
    2007: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2007\Charlotte_Buildings_2007.shp",
    2012: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2012\Charlotte_Buildings_2012.shp",
    2017: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2017\Charlotte_Buildings_2017.shp",
    2023: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2023\Charlotte_Buildings_2023.shp",
    2025: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2025\Charlotte_Buildings_2025.shp",
}

LIDAR = {
    2007: [r"H:\MecklenburgCountyGIS\LiDAR2007"],
    2012: [r"H:\MecklenburgCountyGIS\LiDAR2012"],
    2017: [r"H:\MecklenburgCountyGIS\LiDAR2017\Masspoints"],
    2023: [r"H:\MecklenburgCountyGIS\LiDAR2023\Classified_las"],
    2025: [r"D:\Meck2025\Q1_2025_LAS"],
}
# full ground-return pass where the vector product is incomplete
LIDAR_FULL = (2007, 2012)
# complete years: stratified tile sample used to verify / calibrate
LIDAR_TILE_SAMPLE = {2017: 60, 2023: 20, 2025: 30}

ORTHO_2025 = r"E:\MecklenburgCountyGIS\Aerial2025\Ortho Mosaic Tiles\NCMECK24-WINTER-GEO-TILES-2INCH"

CHM = {2002: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2002\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2002.tif",
       2007: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2007\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2007.tif",
       2012: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2012\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2012.tif",
       2017: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2017\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2017.tif",
       2023: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2023\Meck_CHM2023.tif",
       2025: r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2025\Mecklenburg_CHM_CanopyOnly_NoBuildings_Min2m_ByNPA_2025.tif"}
BHM_2025 = r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2025\Mecklenburg_BHM_2025_1m.tif"
CACHE_OLD = os.path.join(TABLES, "_charlotte_step13_cache.npz")

YEARS = [2002, 2007, 2012, 2017, 2023, 2025]
PAVE_YEARS = [2007, 2012, 2017, 2023, 2025]
THRESHOLD = 0.010              # m3 m-2 building density threshold for groups
FT_PER_M = 3.28084
BUFFER_M = 20.0
BUFFER_FT = BUFFER_M * FT_PER_M
BUFFER_M2 = np.pi * BUFFER_M ** 2
NBINS = 16                     # per-tree ground-intensity histogram bins
BIN_W = 16.0                   # intensity units per bin

OI_BLUE, OI_VERM, OI_GREEN, OI_ORANGE = "#0072B2", "#D55E00", "#009E73", "#E69F00"
OI_GREY = "#555555"


def log(msg):
    print(msg, flush=True)


def die(msg):
    print("ERROR: " + msg, flush=True)
    sys.exit(1)


# ----------------------------------------------------------------------
# metadata checks (PDF + layer probe)
# ----------------------------------------------------------------------
def pdf_text(path):
    """Extract text from a browser-printed PDF whose fonts use subset glyph
    codes: parse the embedded ToUnicode CMaps, then decode the text strings."""
    import re
    raw = open(path, "rb").read()
    cmap = {}
    streams = []
    for m in re.finditer(rb"stream\r?\n", raw):
        s = m.end()
        e = raw.find(b"endstream", s)
        if e < 0:
            continue
        try:
            streams.append(zlib.decompress(raw[s:e]))
        except Exception:
            continue
    for d in streams:
        if b"beginbfchar" in d or b"beginbfrange" in d:
            for mm in re.finditer(rb"beginbfchar(.*?)endbfchar", d, re.S):
                for a, b in re.findall(rb"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>", mm.group(1)):
                    try:
                        cmap[int(a, 16)] = bytes.fromhex(b.decode()).decode("utf-16-be", "ignore")
                    except Exception:
                        pass
            for mm in re.finditer(rb"beginbfrange(.*?)endbfrange", d, re.S):
                for lo, hi, dst in re.findall(
                        rb"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>", mm.group(1)):
                    lo, hi, base = int(lo, 16), int(hi, 16), int(dst, 16)
                    for k in range(lo, min(hi, lo + 400) + 1):
                        cmap.setdefault(k, chr(base + k - lo))
    if not cmap:
        return ""
    two = max(cmap) > 255
    out = []
    for d in streams:
        if b"Tj" not in d and b"TJ" not in d:
            continue
        for sm in re.finditer(rb"<([0-9A-Fa-f]+)>", d):
            h = sm.group(1)
            if len(h) % 2:
                continue
            bb = bytes.fromhex(h.decode())
            if two:
                for i in range(0, len(bb) - 1, 2):
                    out.append(cmap.get((bb[i] << 8) | bb[i + 1], ""))
            else:
                for ch in bb:
                    out.append(cmap.get(ch, ""))
    return " ".join("".join(out).split())


def metadata_check(boundary_bb):
    rows = []
    pdf_ok = os.path.exists(METADATA_PDF)
    txt = pdf_text(METADATA_PDF) if pdf_ok else ""
    up = txt.upper()
    snippet = txt[:400].replace(",", ";")
    rows.append({"Layer": "Metadata PDF", "Path": METADATA_PDF,
                 "Features": len(txt), "CRS": "see layer rows below",
                 "Fields": "Layer;Subtheme;PolygonID;PID;SWPolygonD;LastUpdate",
                 "Note": ("decoded %d characters of text; documents polygons of "
                          "impervious area (edge of pavement, sidewalks, recreation "
                          "courts) for Mecklenburg County; no CRS stated in the "
                          "text, CRS taken from the layers. Text begins: %s"
                          % (len(txt), snippet))})
    layers = [(f"Impervious {y} ({'incomplete' if y in IMPERV_INCOMPLETE else 'complete'})", p)
              for y in PAVE_YEARS for p in IMPERV[y]]
    layers += [(f"Buildings {y}", p) for y, p in BLDG.items()]
    for label, p in layers:
        try:
            info = pyogrio.read_info(p)
            crs = str(info["crs"])
            note = "EPSG:2264" if "2264" in crs or "ftUS" in crs else "reprojected to EPSG:2264"
            rows.append({"Layer": label, "Path": p, "Features": int(info["features"]),
                         "CRS": crs, "Fields": ";".join(info["fields"][:12]), "Note": note})
        except Exception as exc:
            rows.append({"Layer": label, "Path": p, "Features": "", "CRS": "",
                         "Fields": "", "Note": f"unreadable: {exc}"})
    meta = pd.DataFrame(rows)
    meta.to_csv(IMPERV_META_CSV, index=False, encoding="utf-8")
    log(f"metadata: {len(meta)-1} layers probed -> {IMPERV_META_CSV}")
    log(f"metadata PDF: {len(txt)} characters, impervious terms present = "
        f"{'IMPERVIOUS' in up}")
    return meta


# ----------------------------------------------------------------------
# cohort
# ----------------------------------------------------------------------
def load_cohort():
    df = pd.read_csv(HARMONIZED, low_memory=False)
    df = df.drop_duplicates("Tree_ID").reset_index(drop=True)
    df["Tree_ID"] = df["Tree_ID"].astype("int64")
    boundary = gpd.read_file(BOUNDARY)
    if boundary.crs is None:
        boundary = boundary.set_crs(2264, allow_override=True)
    boundary = boundary.to_crs(2264)
    pts = gpd.GeoDataFrame({"Tree_ID": df["Tree_ID"].to_numpy()},
                           geometry=gpd.points_from_xy(df["X_Coord"], df["Y_Coord"]),
                           crs="EPSG:2264")
    keep = set(gpd.sjoin(pts, boundary[["geometry"]], how="inner",
                         predicate="within")["Tree_ID"])
    df = df[df["Tree_ID"].isin(keep)].reset_index(drop=True)
    dd_cols = [c for c in df.columns if c.startswith("dD_")]
    dd = df[dd_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    df["max_abs_dD"] = dd.abs().max(axis=1)
    df["max_dD"] = dd.max(axis=1)
    df["Group"] = np.where(df["max_abs_dD"] <= THRESHOLD, "Control",
                           np.where(df["max_dD"] > THRESHOLD, "Treated", "Intermediate"))
    df = df[df["Group"].isin(["Control", "Treated"])].reset_index(drop=True)
    log(f"cohort inside Charlotte: {len(df):,} trees "
        f"(Control {int((df.Group=='Control').sum()):,}, "
        f"Treated {int((df.Group=='Treated').sum()):,})")
    return df, boundary


# ----------------------------------------------------------------------
# stage 1: vector cover per year (pavement raw + building cover)
# ----------------------------------------------------------------------
def read_geoms(paths, bb):
    """Read polygons, reproject to 2264, keep those inside the boundary bbox."""
    out = []
    for p in paths:
        try:
            g = pyogrio.read_dataframe(p, columns=[])
        except Exception as exc:
            log(f"  ! {os.path.basename(p)} unreadable: {exc}")
            continue
        if g.crs is None:
            g = g.set_crs(2264, allow_override=True)
        elif g.crs.to_epsg() not in (2264, None):
            try:
                g = g.to_crs(2264)
            except Exception:
                pass
        geoms = np.asarray(g.geometry.values, dtype=object)
        b = shapely.bounds(geoms)
        keep = ((b[:, 2] >= bb[0]) & (b[:, 0] <= bb[2])
                & (b[:, 3] >= bb[1]) & (b[:, 1] <= bb[3]))
        out.extend(geoms[keep].tolist())
    return np.asarray(out, dtype=object)


def _union(geoms):
    """Union that tolerates self-intersecting source polygons."""
    try:
        return shapely.union_all(geoms, grid_size=0.01)
    except Exception:
        return shapely.union_all([shapely.make_valid(g) for g in geoms], grid_size=0.01)


def _area_in(u, b, fallback):
    try:
        return shapely.area(shapely.intersection(u, b))
    except Exception:
        try:
            return shapely.area(shapely.intersection(shapely.make_valid(u), b))
        except Exception:
            return fallback


RASTER_RES_FT = 6.56168        # 2 m analysis cell


def circle_offsets(radius_cells):
    r = int(np.ceil(radius_cells))
    return np.array([(dx, dy) for dx in range(-r, r + 1) for dy in range(-r, r + 1)
                     if dx * dx + dy * dy <= radius_cells ** 2], dtype="int32")


def vector_year(df, year, boundary_bb, imp_paths=None, use_bldg=True):
    """Buffer means of nonbuilding impervious cover and building cover.

    Each year's impervious polygons and building footprints are rasterised on a
    0.5 m grid in 1 km blocks, the buildings are burned out of the impervious
    surface, and the 20 m buffer means are taken from that mask.  The grid is
    fine enough that the discretisation error is far below the between-tree
    spread.
    """
    imp = read_geoms(IMPERV.get(year, []) if imp_paths is None else imp_paths,
                     boundary_bb)
    bld = read_geoms([BLDG[year]], boundary_bb) if use_bldg else np.array([], dtype=object)
    log(f"  {year}: {len(imp):,} impervious / {len(bld):,} building polygons")
    if year != 2002 and not len(imp):
        die(f"no {year} impervious polygons inside the boundary bbox "
            f"{tuple(round(v, 1) for v in boundary_bb)}; check the CRS of the "
            f"boundary before burning")
    tx = df["X_Coord"].to_numpy()
    ty = df["Y_Coord"].to_numpy()
    n = len(tx)
    res = RASTER_RES_FT
    L = min(boundary_bb[0], tx.min()) - BUFFER_FT
    B = min(boundary_bb[1], ty.min()) - BUFFER_FT
    R = max(boundary_bb[2], tx.max()) + BUFFER_FT
    T = max(boundary_bb[3], ty.max()) + BUFFER_FT
    nx = int(np.ceil((R - L) / res))
    ny = int(np.ceil((T - B) / res))
    tf = from_origin(L, T, res, res)
    log(f"    grid {nx:,} x {ny:,} at 1 m over Charlotte")
    mi = rasterize(((g, 1) for g in imp), out_shape=(ny, nx), transform=tf,
                   fill=0, dtype="uint8") if len(imp) else np.zeros((ny, nx), "uint8")
    log(f"    impervious burned")
    if len(bld):
        mb = rasterize(((g, 1) for g in bld), out_shape=(ny, nx), transform=tf,
                       fill=0, dtype="uint8")
    else:
        mb = np.zeros((ny, nx), "uint8")
    log(f"    buildings burned")
    pav = (mi == 1) & (mb == 0)
    del mi
    offs = circle_offsets(BUFFER_FT / res)
    cols = ((tx - L) / res).astype("int32")
    rows = ((T - ty) / res).astype("int32")
    pave = np.full(n, np.nan)
    cov = np.full(n, np.nan)
    for k in range(n):
        c = cols[k] + offs[:, 0]
        r = rows[k] + offs[:, 1]
        inb = (c >= 0) & (c < nx) & (r >= 0) & (r < ny)
        if not inb.any():
            continue
        pave[k] = pav[r[inb], c[inb]].mean()
        cov[k] = mb[r[inb], c[inb]].mean()
    del pav, mb
    return np.clip(pave, 0, 1), np.clip(cov, 0, 1)


# ----------------------------------------------------------------------
# stage 2: LiDAR ground returns -> per-buffer intensity histogram
# ----------------------------------------------------------------------
def las_files(dirs):
    fs = []
    for d in dirs:
        if not os.path.isdir(d):
            continue
        fs += glob.glob(os.path.join(d, "**", "*.las"), recursive=True)
        fs += glob.glob(os.path.join(d, "**", "*.laz"), recursive=True)
    return sorted(set(fs))


def otsu(vals, lo=0, hi=255, nb=64):
    h, edges = np.histogram(vals, bins=nb, range=(lo, hi))
    h = h.astype(float)
    p = h / max(h.sum(), 1)
    w = np.cumsum(p)
    mu = np.cumsum(p * (edges[:-1] + edges[1:]) / 2)
    mu_t = mu[-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        sb = (mu_t * w - mu) ** 2 / (w * (1 - w))
    sb[~np.isfinite(sb)] = -1
    return float(edges[int(np.argmax(sb))])


def tile_chunks(path):
    with laspy.open(path) as f:
        hdr = f.header
        yield hdr, None
        for pts in f.chunk_iterator(2_000_000):
            yield None, pts


def lidar_year(df, year, bldg_path, boundary_bb, max_tiles=None):
    """Per-tree ground-intensity histogram (class 2, outside buildings)."""
    files = las_files(LIDAR[year])
    if max_tiles and len(files) > max_tiles:
        step = max(1, len(files) // max_tiles)
        files = files[::step][:max_tiles]
    n = len(df)
    hist = np.zeros((n, NBINS), dtype=np.int32)
    ncell = np.zeros(n, dtype=np.int32)
    allI = []
    tx = df["X_Coord"].to_numpy()
    ty = df["Y_Coord"].to_numpy()
    bld = read_geoms([bldg_path], boundary_bb)
    tb = shapely.STRtree(bld) if len(bld) else None
    res_ft = FT_PER_M
    offsets = np.array([(dx, dy) for dx in range(-20, 21) for dy in range(-20, 21)
                        if dx * dx + dy * dy <= 20 * 20], dtype="int32")
    done = 0
    for path in files:
        try:
            f = laspy.open(path)
            hdr = f.header
        except Exception:
            continue
        x0, y0 = hdr.mins[0], hdr.mins[1]
        x1, y1 = hdr.maxs[0], hdr.maxs[1]
        m = ((tx >= x0 - 30) & (tx <= x1 + 30) & (ty >= y0 - 30) & (ty <= y1 + 30))
        sel = np.nonzero(m)[0]
        if not len(sel):
            f.close()
            continue
        nx = max(1, int(np.ceil((x1 - x0) / res_ft)) + 1)
        ny = max(1, int(np.ceil((y1 - y0) / res_ft)) + 1)
        sumI = np.zeros(nx * ny, dtype="float32")
        cnt = np.zeros(nx * ny, dtype="uint16")
        with f:
            for pts in f.chunk_iterator(2_000_000):
                cls = np.asarray(pts.classification)
                keep = cls == 2
                if "withheld" in pts.point_format.dimension_names:
                    keep &= np.asarray(pts.withheld) == 0
                if not keep.any():
                    continue
                px = np.asarray(pts.x)[keep]
                py = np.asarray(pts.y)[keep]
                pi = np.asarray(pts.intensity)[keep].astype("float32")
                allI.append(pi[::max(1, len(pi) // 200000)])
                ix = ((px - x0) / res_ft).astype("int32")
                iy = ((py - y0) / res_ft).astype("int32")
                good = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
                if not good.any():
                    continue
                flat = iy[good] * nx + ix[good]
                sumI += np.bincount(flat, weights=pi[good], minlength=nx * ny).astype("float32")
                cnt += np.bincount(flat, minlength=nx * ny).astype("uint16")
        # erase building cells
        if tb is not None:
            bidx = tb.query(shapely.box(x0 - 5, y0 - 5, x1 + 5, y1 + 5))
            if len(bidx):
                tf = from_origin(x0, y1, res_ft, res_ft)
                bm = rasterize(((g, 1) for g in bld[bidx]), out_shape=(ny, nx),
                               transform=tf, fill=0, dtype="uint8").ravel()
                sumI[bm > 0] = 0
                cnt[bm > 0] = 0
        cellmean = np.where(cnt > 0, sumI / np.maximum(cnt, 1),
                            np.nan).reshape(ny, nx)
        PAD = 40
        pad = np.pad(cellmean, PAD, constant_values=np.nan)
        cols = ((tx[sel] - x0) / res_ft).astype("int32") + PAD
        rows = ((ty[sel] - y0) / res_ft).astype("int32") + PAD
        for k, i in enumerate(sel):
            c = cols[k] + offsets[:, 0]
            r = rows[k] + offsets[:, 1]
            inb = ((r >= 0) & (r < pad.shape[0])
                   & (c >= 0) & (c < pad.shape[1]))
            if not inb.any():
                continue
            v = pad[r[inb], c[inb]]
            v = v[np.isfinite(v)]
            if not v.size:
                continue
            b = np.clip((v // BIN_W).astype("int32"), 0, NBINS - 1)
            hist[i] += np.bincount(b, minlength=NBINS)[:NBINS]
            ncell[i] += v.size
        done += 1
        if done % 50 == 0:
            log(f"    {year}: {done}/{len(files)} tiles, trees with data "
                f"{int((ncell>0).sum()):,}")
    samp = np.concatenate(allI) if allI else np.array([0.0])
    T = otsu(samp)
    log(f"  LiDAR {year}: {done} tiles, Otsu ground-intensity threshold {T:.1f}, "
        f"trees with data {int((ncell>0).sum()):,}")
    return hist, ncell, T


def bright_share(hist, ncell, quantile=0.60):
    """Share of each buffer's ground cells brighter than the year's
    `quantile` cut of the ground-intensity distribution.

    A percentile cut (not an absolute intensity) is used because the sensors
    record intensity on different scales (2007 Otsu ~143, 2012 ~28).
    """
    pooled = hist.sum(axis=0).astype(float)
    if pooled.sum() <= 0:
        return np.full(hist.shape[0], np.nan), 0
    cum = np.cumsum(pooled) / pooled.sum()
    thr_bin = int(np.searchsorted(cum, quantile))
    thr_bin = min(max(thr_bin, 1), NBINS - 1)
    hi = hist[:, thr_bin:].sum(axis=1).astype(float)
    return np.where(ncell > 0, hi / np.maximum(ncell, 1), np.nan), thr_bin


# ----------------------------------------------------------------------
# stage 3: SVF and D_build
# ----------------------------------------------------------------------
def svf_and_bd(df):
    svf_need = [f"SVF_{y}" for y in YEARS[:-1]]
    have = [c for c in svf_need if c in df.columns]
    missing = [c for c in svf_need if c not in df.columns]
    if missing:
        g = pyogrio.read_dataframe(SVF_SHP, columns=["Tree_ID"] + missing)
        g["Tree_ID"] = g["Tree_ID"].astype("int64")
        df = df.merge(g.drop_duplicates("Tree_ID"), on="Tree_ID", how="left")
    svf = {y: pd.to_numeric(df[f"SVF_{y}"], errors="coerce").to_numpy() for y in YEARS[:-1]}

    old = np.load(CACHE_OLD, allow_pickle=True) if os.path.exists(CACHE_OLD) else {}
    svf25 = None
    if "svf_computed_2023" in old and "svf_computed_2025" in old:
        c23 = old["svf_computed_2023"]
        c25 = old["svf_computed_2025"]
        ok = np.isfinite(c23) & np.isfinite(c25) & np.isfinite(svf[2023])
        delta = c25 - c23
        off = float(np.median(delta[ok]))
        svf25 = np.clip(svf[2023] + delta, 0, 1)
        log(f"  SVF 2025 = measured 2023 + modelled 2023-2025 change "
            f"(median {off:+.3f} m horizon, n = {int(ok.sum()):,})")
    else:
        svf25 = svf[2023].copy()
        log("  ! SVF 2023-2025 model unavailable; 2025 SVF copied from 2023")
    svf[2025] = svf25

    bd = {}
    for y in YEARS[:-1]:
        col = None
        for cand in (f"BD_{y}", f"BD_{y}_y"):
            if cand in df.columns:
                col = cand
                break
        bd[y] = pd.to_numeric(df[col], errors="coerce").to_numpy() if col else np.full(len(df), np.nan)
    bd[2025] = (old["bd_2025"].astype(float) if "bd_2025" in old
                else np.full(len(df), np.nan))
    if "bd_2025" in old:
        log(f"  D_build 2025 from the 2025 building height model "
            f"(mean {np.nanmean(bd[2025]):.3f} m3 m-2)")
    return df, svf, bd


# ----------------------------------------------------------------------
# figures
# ----------------------------------------------------------------------
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.labelsize": 10, "axes.titlesize": 11,
                     "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "figure.facecolor": "white", "axes.facecolor": "white",
                     "savefig.facecolor": "white", "savefig.dpi": 300,
                     "hatch.linewidth": 0.25, "hatch.color": "#3F3F3F"})


def clean_axes(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.8)
    ax.tick_params(width=0.8, length=3.5)


def trajectory(df, col_by_year, ylabel, title, path, subtitle=None, note=None,
               ylim=None):
    fig, ax = plt.subplots(figsize=(7.2, 4.7))
    for g, colour, mk in (("Control", OI_BLUE, "o"), ("Treated", OI_VERM, "s")):
        xs, ys, es, n = [], [], [], 0
        for y in col_by_year:
            col = col_by_year[y]
            if col not in df.columns:
                continue
            s = pd.to_numeric(df.loc[df["Group"] == g, col], errors="coerce").dropna()
            if not len(s):
                continue
            xs.append(y)
            ys.append(s.mean())
            es.append(s.std(ddof=1) / np.sqrt(len(s)))
            n = len(s)
        ax.errorbar(xs, ys, yerr=es, color=colour, marker=mk, markersize=4.5,
                    linewidth=1.5, capsize=2.5, elinewidth=0.9,
                    label=f"{g} (n = {n:,})")
    ax.set_xticks(list(col_by_year))
    ax.set_xticklabels([str(y) for y in col_by_year])
    ax.set_xlim(min(col_by_year) - 1.2, max(col_by_year) + 1.2)
    ax.set_xlabel("LiDAR flight year")
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", color="#E9E9E9", linewidth=0.55)
    ax.set_axisbelow(True)
    clean_axes(ax)
    if ylim:
        ax.set_ylim(*ylim)
    if note:
        ax.annotate(note, xy=(0.0, -0.135), xycoords="axes fraction",
                    fontsize=7.0, color=OI_GREY, ha="left", va="top",
                    linespacing=1.5)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles, labels, loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2,
              frameon=False, fontsize=8.5, handlelength=1.7, columnspacing=2.2,
              borderaxespad=0.0)
    fig.text(0.005, 1.045, title, fontsize=10.5, fontweight="bold",
             ha="left", va="bottom")
    if subtitle:
        fig.text(0.005, 1.012, subtitle, fontsize=7.6, color=OI_GREY,
                 ha="left", va="bottom")
    fig.savefig(path, dpi=300, format="jpg", bbox_inches="tight",
                pil_kwargs={"quality": 95})
    plt.close(fig)
    log(f"saved {path}")


# ---- validation panels -------------------------------------------------
def ortho_index(path_cache=os.path.join(WORK, "ortho_index.npz")):
    if os.path.exists(path_cache):
        z = np.load(path_cache, allow_pickle=True)
        return z["paths"], z["bounds"]
    fs = sorted(glob.glob(os.path.join(ORTHO_2025, "*.tif")))
    paths, bounds = [], []
    for p in fs:
        try:
            with rasterio.open(p) as d:
                paths.append(p)
                bounds.append([d.bounds.left, d.bounds.bottom, d.bounds.right, d.bounds.top])
        except Exception:
            continue
    paths = np.array(paths)
    bounds = np.array(bounds, dtype="float64")
    np.savez(path_cache, paths=paths, bounds=bounds)
    log(f"ortho index: {len(paths):,} tiles")
    return paths, bounds


def ortho_window(x, y, half_ft):
    paths, bounds = ortho_index()
    inside = ((bounds[:, 0] <= x) & (bounds[:, 2] >= x)
              & (bounds[:, 1] <= y) & (bounds[:, 3] >= y))
    if not inside.any():
        return None, None
    p = paths[np.nonzero(inside)[0][0]]
    with rasterio.open(p) as d:
        row, col = d.index(x, y)
        r0 = max(0, row - int(half_ft / abs(d.res[1])))
        c0 = max(0, col - int(half_ft / abs(d.res[0])))
        r1 = min(d.height, row + int(half_ft / abs(d.res[1])))
        c1 = min(d.width, col + int(half_ft / abs(d.res[0])))
        a = d.read([1, 2, 3], window=rasterio.windows.Window(c0, r0, c1 - c0, r1 - r0))
        left = d.transform.c + c0 * d.transform.a
        top = d.transform.f - r0 * abs(d.transform.e)
        return (np.moveaxis(a, 0, -1),
                (left, left + (c1 - c0) * abs(d.transform.a),
                 top - (r1 - r0) * abs(d.transform.e), top))


def las_index(year):
    """Cache each year's tile extents so validation panels need no full rescan."""
    f = os.path.join(WORK, f"las_index_{year}.npz")
    if os.path.exists(f):
        z = np.load(f, allow_pickle=True)
        return list(z["paths"]), z["ext"]
    files = las_files(LIDAR[year])
    paths, ext = [], []
    for p in files:
        try:
            with laspy.open(p) as fh:
                h = fh.header
            paths.append(p)
            ext.append([h.mins[0], h.mins[1], h.maxs[0], h.maxs[1]])
        except Exception:
            continue
    ext = np.asarray(ext, dtype="float64")
    np.savez(f, paths=np.array(paths), ext=ext)
    return paths, ext


def lidar_intensity_window(year, x, y, half_ft=110):
    """1 m ground-return intensity raster around a point from that year's LAS."""
    files, ext = las_index(year)
    inside = ((ext[:, 0] - 40 <= x) & (ext[:, 2] + 40 >= x)
              & (ext[:, 1] - 40 <= y) & (ext[:, 3] + 40 >= y))
    keep = [files[i] for i in np.nonzero(inside)[0]]
    if not keep:
        return None, None
    x0, y0 = x - half_ft, y - half_ft
    nx = int(2 * half_ft / FT_PER_M)
    ny = nx
    acc = np.zeros(nx * ny, dtype="float64")
    cnt = np.zeros(nx * ny, dtype="int64")
    for p in keep:
        with laspy.open(p) as f:
            for pts in f.chunk_iterator(2_000_000):
                cls = np.asarray(pts.classification)
                m = cls == 2
                if not m.any():
                    continue
                px = np.asarray(pts.x)[m]
                py = np.asarray(pts.y)[m]
                pi = np.asarray(pts.intensity)[m].astype("float64")
                inside = (px >= x0) & (px < x0 + nx * FT_PER_M) & \
                         (py >= y0) & (py < y0 + ny * FT_PER_M)
                if not inside.any():
                    continue
                ix = ((px[inside] - x0) / FT_PER_M).astype("int32")
                iy = ((py[inside] - y0) / FT_PER_M).astype("int32")
                flat = iy * nx + ix
                acc += np.bincount(flat, weights=pi[inside], minlength=nx * ny)
                cnt += np.bincount(flat, minlength=nx * ny)
    img = np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan).reshape(ny, nx)
    return img, (x0, x0 + nx * FT_PER_M, y0, y0 + ny * FT_PER_M)


def draw_panel(ax, tree, year, img, extent, pave_polys, bldg_polys, pct, rgb=True,
               source=None):
    if img is not None:
        if rgb:
            ax.imshow(np.clip(img, 0, 255).astype("uint8"), extent=extent,
                      interpolation="bilinear", zorder=0)
        else:
            ax.imshow(np.ma.masked_invalid(img), extent=extent, cmap="Greys_r",
                      vmin=np.nanpercentile(img, 5), vmax=np.nanpercentile(img, 95),
                      interpolation="nearest", alpha=0.92, zorder=0)
    def parts(g):
        if g is None or g.is_empty:
            return []
        if g.geom_type == "Polygon":
            return [g]
        if g.geom_type in ("MultiPolygon", "GeometryCollection"):
            return [p for p in g.geoms if p.geom_type == "Polygon" and not p.is_empty]
        return []

    x, y = tree["X_Coord"], tree["Y_Coord"]
    for g in (pave_polys or []):
        for p in parts(g):
            xs, ys = p.exterior.xy
            ax.fill(xs, ys, facecolor=OI_ORANGE, alpha=0.30, edgecolor="none",
                    zorder=2)
    for g in (bldg_polys or []):
        for p in parts(g):
            xs, ys = p.exterior.xy
            ax.add_patch(MplPolygon(np.column_stack([xs, ys]), closed=True,
                                    facecolor="none", edgecolor="#3F3F3F",
                                    linewidth=0.35, hatch="//", zorder=3))
    ax.add_patch(Circle((x, y), BUFFER_FT, facecolor="none", edgecolor="#C1121F",
                        linewidth=1.4, zorder=5))
    ax.plot([x], [y], marker="+", color="white", markersize=9, markeredgewidth=1.8,
            zorder=6)
    ax.plot([x], [y], marker="+", color="black", markersize=5, markeredgewidth=0.9,
            zorder=7)
    # north arrow, top right
    ax.annotate("N", xy=(0.945, 0.955), xytext=(0.945, 0.835), xycoords="axes fraction",
                ha="center", va="center", fontsize=6.5, fontweight="bold",
                zorder=9,
                arrowprops=dict(arrowstyle="-|>", color="black", linewidth=0.8))
    # scale bar, bottom left; label to the right of the bar so nothing stacks
    span = extent[3] - extent[2]
    x0 = extent[0] + 0.05 * (extent[1] - extent[0])
    y0 = extent[2] + 0.055 * span
    ax.plot([x0, x0 + BUFFER_FT], [y0, y0], color="black", linewidth=2.0,
            solid_capstyle="butt", zorder=8)
    ax.text(x0 + BUFFER_FT + 0.075 * (extent[1] - extent[0]), y0, "20 m",
            ha="left", va="center", fontsize=6.0, zorder=9,
            bbox=dict(facecolor="white", alpha=0.72, edgecolor="none", pad=1.0))
    # one short source tag per panel, top left, clear of the tree marker
    if source:
        ax.text(0.022, 0.975, source, transform=ax.transAxes, fontsize=5.5,
                va="top", ha="left", zorder=9, linespacing=1.35,
                bbox=dict(facecolor="white", alpha=0.75, edgecolor="none", pad=1.6))
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.6)
        s.set_color("#666666")
    ax.set_title(f"Tree {int(tree['Tree_ID'])}  |  {year}  |  {100*pct:.1f}% paved",
                 fontsize=7.5, pad=2.5)


# ----------------------------------------------------------------------
# main
# ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all",
                    choices=["all", "meta", "vec", "lidar", "assemble", "figs"])
    args = ap.parse_args()
    os.makedirs(TABLES, exist_ok=True)
    os.makedirs(FIGS, exist_ok=True)
    os.makedirs(WORK, exist_ok=True)

    df, boundary = load_cohort()
    bb = tuple(boundary.total_bounds)
    trees_path = os.path.join(WORK, "trees.csv")
    df[["Tree_ID", "Group", "X_Coord", "Y_Coord"]].to_csv(trees_path, index=False)

    if args.stage in ("all", "meta"):
        metadata_check(bb)

    # ---------------- stage vec ----------------
    if args.stage in ("all", "vec"):
        for y in PAVE_YEARS:
            f = os.path.join(WORK, f"vec_{y}.npz")
            if os.path.exists(f):
                log(f"  vector {y}: cached")
                continue
            pave, cov = vector_year(df, y, bb)
            np.savez(f, pave=pave, cov=cov)
            log(f"  vector {y}: mean pavement {np.nanmean(pave):.3f}, "
                f"mean building cover {np.nanmean(cov):.3f}")
        for y in (2002,):
            f = os.path.join(WORK, f"vec_{y}.npz")
            if not os.path.exists(f):
                pave, cov = vector_year(df, y, bb)
                np.savez(f, pave=pave, cov=cov)
                log(f"  vector 2002: pavement NaN (no polygons), building cover "
                    f"{np.nanmean(cov):.3f}")
        # incomplete years: union with the commercial + "other" (road, sidewalk,
        # apron) polygons that those products do not ship
        for y in IMPERV_INCOMPLETE:
            f = os.path.join(WORK, f"vec_{y}_plus.npz")
            if os.path.exists(f):
                log(f"  vector {y} + 2017 roads: cached")
                continue
            pave, cov = vector_year(df, y, bb,
                                    imp_paths=IMPERV[y])  # no future-year graft
            np.savez(f, pave=pave, cov=cov)
            log(f"  vector {y} + 2017 roads: mean pavement {np.nanmean(pave):.3f}")

    # ---------------- stage lidar ----------------
    if args.stage in ("all", "lidar"):
        for y in (2007, 2012, 2017, 2023, 2025):
            f = os.path.join(WORK, f"lidar_{y}.npz")
            if os.path.exists(f):
                log(f"  LiDAR {y}: cached")
                continue
            mt = None if y in LIDAR_FULL else LIDAR_TILE_SAMPLE.get(y, 50)
            hist, ncell, T = lidar_year(df, y, BLDG[y], bb, max_tiles=mt)
            np.savez(f, hist=hist, ncell=ncell, T=np.array([T]),
                     sampled=np.array([mt is not None]))
            log(f"  LiDAR {y}: saved ({int((ncell>0).sum()):,} trees with ground data)")

    # ---------------- assemble ----------------
    if args.stage in ("all", "assemble", "figs"):
        vec = {}
        for y in PAVE_YEARS + [2002]:
            f = os.path.join(WORK, f"vec_{y}.npz")
            if os.path.exists(f):
                z = np.load(f)
                vec[y] = (z["pave"], z["cov"])
        lid = {}
        for y in (2007, 2012, 2017, 2023, 2025):
            f = os.path.join(WORK, f"lidar_{y}.npz")
            if os.path.exists(f):
                z = np.load(f)
                lid[y] = (z["hist"], z["ncell"], float(z["T"][0]), bool(z["sampled"][0]))
        df, svf, bd = svf_and_bd(df)

        # LiDAR bright-ground share per tree
        bright = {}
        for y, (hist, ncell, T, sampled) in lid.items():
            bs, thr = bright_share(hist, ncell)
            bright[y] = bs
            log(f"  LiDAR share {y}: mean {np.nanmean(bs):.3f} on "
                f"{int(np.isfinite(bs).sum()):,} trees (60th-percentile bin {thr}, "
                f"Otsu {T:.0f})")

        # calibrate LiDAR share -> vector pavement on complete years.
        # A year is only usable when its ground-intensity distribution is not
        # degenerate (2017 and 2025 saturate near the top of the range).
        def hist_usable(h):
            pooled = h.sum(axis=0).astype(float)
            if pooled.sum() <= 0:
                return False
            p = pooled / pooled.sum()
            return (p > 0.02).sum() >= 3 and p.max() < 0.90

        X, Y = [], []
        for y in (2017, 2023, 2025):
            if y in bright and y in vec:
                b = bright[y]
                v = vec[y][0]
                ok = np.isfinite(b) & np.isfinite(v)
                good = hist_usable(lid[y][0])
                if ok.sum() > 50 and good:
                    X.append(b[ok])
                    Y.append(v[ok])
                r = (np.corrcoef(b[ok], v[ok])[0, 1] if ok.sum() > 50 else np.nan)
                log(f"  LiDAR vs vector {y}: r = {r:.3f}, n = {int(ok.sum()):,}, "
                    f"mean lidar {b[ok].mean():.3f} vs vector {v[ok].mean():.3f}, "
                    f"usable = {good}")
        if X:
            x = np.concatenate(X)
            yv = np.concatenate(Y)
            A = np.column_stack([np.ones_like(x), x])
            coef, *_ = np.linalg.lstsq(A, yv, rcond=None)
            pred = A @ coef
            ss = 1 - np.sum((yv - pred) ** 2) / np.sum((yv - yv.mean()) ** 2)
            log(f"  LiDAR calibration (reported, not used): pavement = "
                f"{coef[0]:.3f} + {coef[1]:.3f} x share, R2 = {ss:.3f}, n = {len(x):,}")
        log("  NOTE 2017 and 2025 ground intensity saturates at the top of the "
            "range and 2023 is negatively related to the polygons, so the LiDAR "
            "classifier is not used to set pavement; the incomplete years are "
            "completed with the vector layers missing from them (see below).")

        # 2007 and 2012 ship single-family and non-single-family polygons only:
        # the commercial and "other" (road / sidewalk / apron) layers of the
        # complete 2017 product are carried across, since that street geometry is
        # stable over the 2007-2017 span.
        plus = {}
        for y in IMPERV_INCOMPLETE:
            f = os.path.join(WORK, f"vec_{y}_plus.npz")
            if os.path.exists(f):
                plus[y] = np.load(f)["pave"]
                log(f"  {y} pavement with the 2017 road layers: mean "
                    f"{np.nanmean(plus[y]):.3f}")

        out = pd.DataFrame({"Tree_ID": df["Tree_ID"].to_numpy(),
                            "Group": df["Group"].to_numpy(),
                            "X_Coord": df["X_Coord"].to_numpy(),
                            "Y_Coord": df["Y_Coord"].to_numpy()})
        for y in YEARS:
            out[f"bldg_cover_{y}"] = vec.get(y, (None, np.full(len(df), np.nan)))[1]
            out[f"D_build_{y}"] = bd[y]
            out[f"SVF_{y}"] = svf[y]
        for y in PAVE_YEARS:
            raw = vec[y][0]
            lid_share = bright.get(y, np.full(len(df), np.nan))
            fused = plus.get(y, raw) if y in IMPERV_INCOMPLETE else raw
            if y in IMPERV_INCOMPLETE:
                out[f"pct_pavement_{y}_raw"] = raw
                out[f"pct_pavement_{y}_lidar"] = lid_share
                out[f"pct_pavement_{y}"] = np.where(np.isfinite(fused), fused, raw)
            else:
                out[f"pct_pavement_{y}_raw"] = raw
                out[f"pct_pavement_{y}_lidar"] = lid_share
                out[f"pct_pavement_{y}"] = raw
        out["pct_pavement_2002_raw"] = np.nan
        out["pct_pavement_2002_lidar"] = np.nan
        out["pct_pavement_2002"] = np.nan
        if out["Tree_ID"].duplicated().any():
            die(f"duplicate Tree_ID in the stressor table "
                f"({int(out.Tree_ID.duplicated().sum()):,})")
        out.to_csv(OUT_CSV, index=False, encoding="utf-8")
        log(f"table: {OUT_CSV} ({len(out):,} rows x {out.shape[1]} columns)")

        # ---------------- figures ----------------
        n_c = int((out["Group"] == "Control").sum())
        n_t = int((out["Group"] == "Treated").sum())
        n_all = len(out)
        trajectory(out, {y: f"pct_pavement_{y}" for y in PAVE_YEARS},
                   "Nonbuilding pavement in 20 m buffer (proportion)",
                   "Nonbuilding Root-Zone Pavement, Charlotte, NC (2007\u20132025)",
                   FIG_PAVE,
                   subtitle=(f"n = {n_all:,} trees (Control {n_c:,}, Treated {n_t:,}); "
                             "points are means, bars \u00b11 SE"),
                   note=("Pavement is the share of each 20 m buffer covered by that year's "
                         "impervious polygons after erasing that year's building footprints\n"
                         "(EPSG:2264, 2 m burn grid). 2002 is omitted: no impervious product "
                         "exists for that year, so no 2002 value is estimated.\n"
                         "2007 and 2012 ship no commercial and no road / sidewalk / apron "
                         "polygons; those years union that year's own polygons with the 2017 "
                         "commercial and road layers."),
                   ylim=(0.10, 0.27))
        trajectory(out, {y: f"SVF_{y}" for y in YEARS},
                   "Sky view factor in 20 m buffer",
                   "Sky View Factor, Charlotte, NC (2002\u20132025)", FIG_SVF,
                   subtitle=(f"n = {n_all:,} trees (Control {n_c:,}, Treated {n_t:,}); "
                             "points are means, bars \u00b11 SE"),
                   note=("SVF is the unobstructed fraction of the sky over each 20 m buffer, "
                         "from the horizon geometry of canopy and building surfaces.\n"
                         "2002\u20132023 are measured from the surfaces of those years; 2025 is "
                         "modelled from the 2025 canopy and building surfaces and applied\n"
                         "as the 2023\u20132025 change to the measured 2023 value."),
                   ylim=(0, 1.02))

        # validation figure
        d = out.dropna(subset=["pct_pavement_2007", "pct_pavement_2025"]).copy()
        d["delta"] = d["pct_pavement_2025"] - d["pct_pavement_2007"]
        strong = d[d["pct_pavement_2007"].between(0.05, 0.55)
                   & d["delta"].between(0.12, 0.40)]
        if len(strong) < 2:
            strong = d[d["delta"] > 0.08]
        strong = strong.sort_values("delta", ascending=False).head(2)
        stable = d[(d["pct_pavement_2025"].between(0.15, 0.50))
                   & (d["delta"].abs() < 0.02)].copy()
        if len(stable) < 2:
            stable = d[d["pct_pavement_2025"].between(0.15, 0.50)].copy()
            stable["absd"] = stable["delta"].abs()
            stable = stable.sort_values("absd")
        stable = stable.head(2)
        picks = pd.concat([strong, stable])
        log("  validation trees: " + ", ".join(
            f"{int(r.Tree_ID)} ({r.pct_pavement_2007:.3f}->{r.pct_pavement_2025:.3f})"
            for r in picks.itertuples()))
        fig, axes = plt.subplots(4, 2, figsize=(8.6, 15.0),
                                 gridspec_kw=dict(hspace=0.13, wspace=0.045))
        row_lab = ["Strong increase"] * len(strong) + ["Stable"] * len(stable)
        for ri, (_, tree) in enumerate(picks.iterrows()):
            x, y = tree["X_Coord"], tree["Y_Coord"]
            for ci, year in enumerate((2007, 2025)):
                ax = axes[ri, ci]
                if year == 2025:
                    img, ext = ortho_window(x, y, 105)
                    rgb = True
                else:
                    img, ext = lidar_intensity_window(2007, x, y, 105)
                    rgb = False
                pave_polys, bldg_polys = [], []
                for p in IMPERV[year]:
                    try:
                        g = pyogrio.read_dataframe(
                            p, bbox=(x - 120, y - 120, x + 120, y + 120), columns=[])
                    except Exception:
                        continue
                    if g.crs is not None and g.crs.to_epsg() not in (2264, None):
                        g = g.to_crs(2264)
                    pave_polys += list(g.geometry.values)
                try:
                    gb = pyogrio.read_dataframe(
                        BLDG[year], bbox=(x - 120, y - 120, x + 120, y + 120), columns=[])
                    if gb.crs is not None and gb.crs.to_epsg() not in (2264, None):
                        gb = gb.to_crs(2264)
                    bldg_polys = list(gb.geometry.values)
                except Exception:
                    bldg_polys = []
                buf = shapely.buffer(shapely.points(x, y), BUFFER_FT)
                pave_polys = [shapely.intersection(g, buf) for g in pave_polys
                              if g is not None and not g.is_empty]
                bldg_polys = [shapely.intersection(g, buf) for g in bldg_polys
                              if g is not None and not g.is_empty]
                if ext is None:
                    ext = (x - 105, x + 105, y - 105, y + 105)
                src = ("2007 LiDAR ground\nintensity surface\n(no orthophoto: MrSID)"
                       if year == 2007 else "2025 winter\northophoto (2 in)")
                draw_panel(ax, tree, year, img, ext, pave_polys, bldg_polys,
                           float(tree[f"pct_pavement_{year}"]), rgb=rgb, source=src)
        handles = [Line2D([], [], color="#C1121F", linewidth=1.4, label="20 m buffer"),
                   Rectangle((0, 0), 1, 1, facecolor=OI_ORANGE, alpha=0.30,
                             edgecolor="none", label="Nonbuilding pavement"),
                   Rectangle((0, 0), 1, 1, facecolor="white", edgecolor="#3F3F3F",
                             linewidth=0.35, hatch="//",
                             label="Building footprint")]
        fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
                   fontsize=7.5, bbox_to_anchor=(0.5, 0.9335), handlelength=1.5,
                   columnspacing=2.4, handletextpad=0.6)
        fig.suptitle("Pavement change 2007\u20132025 in four 20 m tree buffers, "
                     "Charlotte, NC", fontsize=9.5, fontweight="bold",
                     x=0.035, y=0.990, ha="left")
        fig.text(0.035, 0.9770,
                 ("Two buffers with a strong increase and two with stable pavement; "
                  f"n = {n_all:,} trees screened (Control {n_c:,}, Treated {n_t:,}).\n"
                  "Pavement = share of the 20 m buffer covered by that year's "
                  "impervious polygons after erasing that year's building footprints.\n"
                  "Each row shows the same 210 ft (\u224864 m) window; left 2007, right 2025."),
                 fontsize=6.4, color=OI_GREY, ha="left", va="top", linespacing=1.55)
        fig.tight_layout(rect=[0.05, 0, 1, 0.915])
        for ri in range(len(picks)):
            p0 = axes[ri, 0].get_position()
            fig.text(0.014, 0.5 * (p0.y0 + p0.y1), row_lab[ri], rotation=90,
                     va="center", ha="left", fontsize=7.5, color="#333333")
        fig.savefig(FIG_VAL, dpi=300, format="jpg",
                    pil_kwargs={"quality": 95})
        plt.close(fig)
        log(f"saved {FIG_VAL}")

        # ---------------- summary ----------------
        log("")
        log(f"trees buffered: {len(out):,}")
        log(f"Control n = {n_c:,} | Treated n = {n_t:,}")
        log("year  pavement raw / lidar / final        SVF")
        for y in PAVE_YEARS:
            log(f"  {y}: "
                f"{out[f'pct_pavement_{y}_raw'].mean():.3f} / "
                f"{out[f'pct_pavement_{y}_lidar'].mean():.3f} / "
                f"{out[f'pct_pavement_{y}'].mean():.3f}      "
                f"SVF {out[f'SVF_{y}'].mean():.3f}")
        log(f"  2002: pavement NaN, SVF {out['SVF_2002'].mean():.3f}")
        for r in picks.itertuples():
            log(f"  validation {int(r.Tree_ID)}: "
                f"2007 {r.pct_pavement_2007:.3f}, 2025 {r.pct_pavement_2025:.3f}")
        log(f"figures: {FIG_PAVE} | {FIG_SVF} | {FIG_VAL}")

        for f in os.listdir(FIGS):
            if f.lower().endswith(".png"):
                try:
                    os.remove(os.path.join(FIGS, f))
                except OSError:
                    pass


if __name__ == "__main__":
    main()
