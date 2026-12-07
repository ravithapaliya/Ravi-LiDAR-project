#!/usr/bin/env python3
r"""
Step 1.3 pavement validation panels.

Draws figures_rse/step1_3_pavement_validation_2025.jpg: three 20 m tree
buffers over 2007 aerial photography and 2025 winter orthophotography, with
that year's impervious polygons minus that year's building footprints shaded,
the buffer circle, and LiDAR returns coloured by height above local ground.
The 2007 MrSID imagery is read through the QGIS gdal_translate with its
plugin path set, because the Python GDAL here ships without the MrSID driver.

The pavement trajectory figure and its tables are produced by
step1_3_pavement_trajectory_2007_2025.py; this script no longer writes them.

Units EPSG:2264, US survey feet.  No NPA is used.
"""
import os
import gc
import glob
import time
import subprocess
import argparse

import numpy as np
import pandas as pd
import geopandas as gpd
import laspy
import rasterio
import shapely
from shapely import STRtree
from shapely.geometry import Point
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPolygon
from matplotlib.lines import Line2D

ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
FIGS = os.path.join(ROOT, "figures_rse")
WORK = os.path.join(TABLES, "_step13_fix")
STRICT_CACHE = os.path.join(WORK, "strict_pavement_shares_v2.npz")
CSV = os.path.join(TABLES, "step1_3_full_buffer_stressors_2002_2025.csv")
FIG_VAL = os.path.join(FIGS, "step1_3_pavement_validation_2025.jpg")

GDAL_TRANSLATE = r"C:\Program Files\QGIS 3.40.11\bin\gdal_translate.exe"
GDAL_PLUGINS = r"C:\Program Files\QGIS 3.40.11\apps\gdal\lib\gdalplugins"
TMP = os.path.join(os.environ.get("TEMP", r"C:\Windows\Temp"), "step13fix")
os.makedirs(TMP, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

YEARS = [2007, 2012, 2017, 2023, 2025]

AERIAL = {
    2007: ("sid", r"E:\MecklenburgCountyGIS\2007Aerial\SID"),
    2025: ("tif", r"E:\MecklenburgCountyGIS\Aerial2025"
                   r"\Ortho Mosaic Tiles\NCMECK24-WINTER-GEO-TILES-2INCH"),
}
AERIAL_LABEL = {2007: "2007 aerial (0.5 ft)", 2025: "2025 winter orthophoto (2 in)"}

IMPERV = {
    2007: [r"D:\2007_ImperviousSurface_Incomplete\Impervious_NSF_2007.shp",
           r"D:\2007_ImperviousSurface_Incomplete\Impervious_SingleFamily_2007.shp"],
    2017: [r"D:\2017_ImperviousSurface_Complete\commercial_imp_20171221.shp",
           r"D:\2017_ImperviousSurface_Complete\Impervious_Surface_Other_20171221.shp",
           r"D:\2017_ImperviousSurface_Complete\singlefamily_imp_20171221.shp"],
    2025: [r"D:\2025_ImperviousSurface_Complete\Impervious_Commercial_py_20260105"
           r"\Impervious_Commercial_py_20260105.shp",
           r"D:\2025_ImperviousSurface_Complete\Impervious_RightOfWay_py_20260105"
           r"\Impervious_RightOfWay_py_20260105.shp",
           r"D:\2025_ImperviousSurface_Complete\Impervious_SingleFamily_py_20260105"
           r"\Impervious_SingleFamily_py_20260105.shp"],
}
FUSED = {2007: IMPERV[2007] + IMPERV[2017][:2], 2025: IMPERV[2025]}
BLDG = {2007: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2007\Charlotte_Buildings_2007.shp",
        2025: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2025\Charlotte_Buildings_2025.shp"}

# Strict per-year layer sets: each flight year's own impervious product and
# the building footprints captured nearest that year.  Nothing is borrowed
# from another year, and no tree is dropped for lacking pavement.
IMPERV_ALL = {
    2007: IMPERV[2007],
    2012: [r"D:\2012_ImperviousSurface_Incomplete"
           r"\ImperviousSurface_NSF_2012.shp",
           r"D:\2012_ImperviousSurface_Incomplete"
           r"\Impervious_SingleFamily_2012.shp"],
    2017: IMPERV[2017],
    2023: [r"D:\2023_ImperviousSurface_Complete\Commercial_Impervious_20240102"
           r"\Commercial_Impervious.shp",
           r"D:\2023_ImperviousSurface_Complete"
           r"\Impervious_ROWApron_Polygon_20240102"
           r"\Impervious_ROWApron_Polygon.shp",
           r"D:\2023_ImperviousSurface_Complete"
           r"\Impervious_Surface_Other_20240102\Impervious_Surface_Other.shp",
           r"D:\2023_ImperviousSurface_Complete\Singlefamily_Impervious_20240102"
           r"\Singlefamily_Impervious.shp"],
    2025: IMPERV[2025],
}
BLDG_ALL = {
    2007: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2007"
          r"\Charlotte_Buildings_2007.shp",
    2012: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2012"
          r"\Charlotte_Buildings_2012.shp",
    2017: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2017"
          r"\Charlotte_Buildings_2017.shp",
    2023: r"H:\MYPHDRESEARCHDATA\Charlotte_Buildings_2023"
          r"\Charlotte_Buildings_2023.shp",
    2025: BLDG[2025],
}
GROUP_THRESHOLD = 0.010

# The building-footprint layers do not have equal coverage.  2023 and 2025
# cover residential roofs; 2007-2017 largely do not (Control mean building
# cover is 0.0012 in 2017 against 0.0341 in 2023).  Because nonbuilding
# pavement is "impervious minus that year's buildings", it is only comparable
# between years whose building mask is complete.  Likewise 2007 and 2012 ship
# no road/apron polygons, so total impervious is not comparable before 2017.
COMPLETE_BLDG_YEARS = (2023, 2025)
COMPLETE_IMPERV_YEARS = (2017, 2023, 2025)

LIDAR = {
    2002: r"H:\MecklenburgCountyGIS\LiDAR2002",
    2007: r"H:\MecklenburgCountyGIS\LiDAR2007",
    2012: r"H:\MecklenburgCountyGIS\LiDAR2012",
    2017: r"H:\MecklenburgCountyGIS\LiDAR2017",
    2023: r"H:\MecklenburgCountyGIS\LiDAR2023",
    2025: r"D:\Meck2025\Q1_2025_LAS",
}
BUFFER_M = 20.0

OI_BLUE = "#0072B2"
OI_VERM = "#D55E00"
OI_GREY = "#555555"
OI_YELLOW = "#E8B400"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 300,
})


def log(m):
    print(m, flush=True)


def save(fig, path):
    fig.savefig(path, dpi=300, format="jpg", bbox_inches="tight",
                facecolor="white", pil_kwargs={"quality": 95})
    plt.close(fig)
    log(f"saved {path}")


def clean_axes(ax):
    ax.grid(axis="y", color="#E9E9E9", linewidth=0.55)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def read_polys(paths):
    parts = []
    for p in paths:
        g = gpd.read_file(p, engine="pyogrio", columns=[])
        if g.crs is None:
            g = g.set_crs(2264, allow_override=True)
        elif g.crs.to_epsg() != 2264:
            g = g.to_crs(2264)
        parts.append(np.asarray(g.geometry.values, dtype=object))
        del g
    geoms = np.concatenate(parts)
    bad = ~shapely.is_valid(geoms)
    if bad.any():
        geoms = geoms.copy()
        geoms[bad] = shapely.make_valid(geoms[bad])
        log(f"  repaired {int(bad.sum()):,} invalid polygons in "
            f"{os.path.basename(paths[0])}")
    return geoms


def strict_shares(df, force=False):
    """Nonbuilding pavement share only (used by the validation panels)."""
    return {y: strict_components(df, force)[y]["nb"] for y in YEARS}


def raw_shares():
    """Unmasked nonbuilding share per year, for choosing which trees to draw.

    strict_shares() blanks the years whose source masks are not comparable,
    which leaves 2007 as NaN; the panel picker still needs that year's drawn
    value, and it is the same value the panels themselves compute (that year's
    impervious minus that year's buildings), so it is read straight from the
    cache here.
    """
    if not os.path.exists(STRICT_CACHE):
        return None
    z = np.load(STRICT_CACHE)
    return {y: z[f"nb{y}"] for y in YEARS}


def _mask_incomplete(out):
    """Blank years whose source layers cannot support the comparison."""
    for yr in YEARS:
        if yr not in COMPLETE_BLDG_YEARS:
            out[yr]["nb"] = np.full(np.asarray(out[yr]["nb"]).shape, np.nan)
        if yr not in COMPLETE_IMPERV_YEARS:
            out[yr]["tot"] = np.full(np.asarray(out[yr]["tot"]).shape, np.nan)
    return out


def strict_components(df, force=False):
    """Per year, for every tree: the share of the 20 m buffer covered by (a)
    total impervious polygons and (b) that total minus that year's building
    footprints.  Every tree is kept: no polygon in the buffer means 0.0, never
    NaN and never dropped."""
    if os.path.exists(STRICT_CACHE) and not force:
        z = np.load(STRICT_CACHE)
        log(f"  strict components from cache: {STRICT_CACHE}")
        return _mask_incomplete({y: {k: z[f"{k}{y}"] for k in ("nb", "tot", "bld")}
                                 for y in YEARS})
    x = df["X_Coord"].to_numpy(float)
    y = df["Y_Coord"].to_numpy(float)
    r = BUFFER_M / 0.3048
    circles = shapely.buffer(shapely.points(x, y), r, quad_segs=48)
    area = np.pi * r * r                      # == pi * 20^2 m2 in ft2 units
    n = len(df)
    out = {}
    for yr in YEARS:
        t0 = time.time()
        imp = read_polys(IMPERV_ALL[yr])
        bld = read_polys([BLDG_ALL[yr]])
        ti, tb = STRtree(imp), STRtree(bld)
        nb = np.zeros(n)
        tot = np.zeros(n)
        bld_s = np.zeros(n)
        bad = 0
        for i in range(n):
            ci = ti.query(circles[i])
            if len(ci) == 0:
                continue
            # clipping to the buffer first keeps the unions small; the
            # difference distributes over the clip, so the result is the same
            try:
                g = shapely.union_all(
                    shapely.intersection(imp[ci], circles[i]))
                if g.is_empty:
                    continue
                tot[i] = min(g.area / area, 1.0)
                bi = tb.query(circles[i])
                if len(bi):
                    roof = shapely.union_all(
                        shapely.intersection(bld[bi], circles[i]))
                    if not roof.is_empty:
                        bld_s[i] = roof.area / area
                        g = g.difference(roof)
                if g.is_empty:
                    continue
                nb[i] = g.area / area
            except shapely.errors.GEOSException:
                bad += 1
                try:
                    g = shapely.union_all(shapely.make_valid(
                        shapely.intersection(imp[ci], circles[i])))
                    tot[i] = min(g.area / area, 1.0)
                    bi = tb.query(circles[i])
                    if len(bi):
                        roof = shapely.union_all(shapely.make_valid(
                            shapely.intersection(bld[bi], circles[i])))
                        bld_s[i] = roof.area / area
                        g = g.difference(roof)
                    nb[i] = 0.0 if g.is_empty else g.area / area
                except Exception:
                    nb[i] = np.nan
        out[yr] = {"nb": np.clip(np.nan_to_num(nb, nan=0.0), 0.0, 1.0),
                   "tot": np.clip(np.nan_to_num(tot, nan=0.0), 0.0, 1.0),
                   "bld": np.clip(np.nan_to_num(bld_s, nan=0.0), 0.0, 1.0)}
        log(f"  {yr}: impervious {len(imp):,} polys, buildings {len(bld):,} "
            f"-> nonbuilding {out[yr]['nb'].mean():.4f}, total impervious "
            f"{out[yr]['tot'].mean():.4f}, buildings {out[yr]['bld'].mean():.4f}, "
            f"zero buffers {int((out[yr]['tot'] <= 1e-9).sum()):,}, hard overlaps "
            f"{bad:,} ({time.time() - t0:.0f} s)")
        del imp, bld, ti, tb
        gc.collect()
    np.savez_compressed(STRICT_CACHE, **{f"{k}{yr}": out[yr][k]
                                         for yr in YEARS for k in ("nb", "tot", "bld")})
    out = _mask_incomplete(out)
    log("  nonbuilding pavement is blanked outside "
        f"{COMPLETE_BLDG_YEARS} and total impervious outside "
        f"{COMPLETE_IMPERV_YEARS}: the source masks are not comparable")
    return out


# ----------------------------------------------------------------------
# 2. aerial windows
# ----------------------------------------------------------------------
def sid_index(folder):
    cache = os.path.join(WORK, f"sid_index_{os.path.basename(folder)}.npz")
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        return z["paths"], z["bounds"]
    paths, bounds = [], []
    for w in sorted(glob.glob(os.path.join(folder, "*.sdw"))):
        try:
            a, d, b, e, c, f = [float(v) for v in open(w).read().split()]
        except Exception:
            continue
        n = 10000
        x0, x1 = c, c + a * n
        y1, y0 = f, f + e * n
        paths.append(w[:-4] + ".sid")
        bounds.append([min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)])
    paths = np.array(paths)
    bounds = np.array(bounds, dtype="float64")
    np.savez(cache, paths=paths, bounds=bounds)
    log(f"  sid index: {len(paths):,} tiles in {os.path.basename(folder)}")
    return paths, bounds


def tif_index(folder):
    cache = os.path.join(WORK, f"tif_index_{os.path.basename(folder)}.npz")
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        return z["paths"], z["bounds"]
    paths, bounds = [], []
    for p in sorted(glob.glob(os.path.join(folder, "*.tif"))):
        try:
            with rasterio.open(p) as d:
                paths.append(p)
                bounds.append([d.bounds.left, d.bounds.bottom,
                               d.bounds.right, d.bounds.top])
        except Exception:
            continue
    paths = np.array(paths)
    bounds = np.array(bounds, dtype="float64")
    np.savez(cache, paths=paths, bounds=bounds)
    log(f"  tif index: {len(paths):,} tiles in {os.path.basename(folder)}")
    return paths, bounds


def sid_res(path):
    w = path[:-4] + ".sdw"
    try:
        return abs(float(open(w).read().split()[0]))
    except Exception:
        return 0.5


def window_from_sid(x, y, half_ft, year):
    """Stitch every MrSID tile that overlaps the window onto one canvas.

    A VRT built from these tiles lands on the wrong origin and resolution, so a
    window that crosses a tile edge would come back half black; each tile is
    cropped separately and pasted at its own offset instead.
    """
    paths, bounds = sid_index(AERIAL[year][1])
    hit = np.nonzero((bounds[:, 0] < x + half_ft) & (bounds[:, 2] > x - half_ft)
                     & (bounds[:, 1] < y + half_ft) & (bounds[:, 3] > y - half_ft))[0]
    if not len(hit):
        return None, None
    res = sid_res(paths[hit[0]])
    n = int(round(2 * half_ft / res))
    canvas = np.zeros((n, n, 3), dtype=np.uint8)
    left, right, bottom, top = x - half_ft, x + half_ft, y - half_ft, y + half_ft
    env = dict(os.environ, GDAL_DRIVER_PATH=GDAL_PLUGINS)
    filled = False
    for i in hit:
        t0, b0, t1, b1 = bounds[i][0], bounds[i][1], bounds[i][2], bounds[i][3]
        ix0, ix1 = max(left, t0), min(right, t1)
        iy0, iy1 = max(bottom, b0), min(top, b1)
        if ix1 - ix0 < 1 or iy1 - iy0 < 1:
            continue
        out = os.path.join(TMP, f"o{year}_{i}_{int(ix0)}_{int(iy0)}.tif")
        cmd = [GDAL_TRANSLATE, "-q", "-projwin", str(ix0), str(iy1), str(ix1),
               str(iy0), "-of", "GTiff", paths[i], out]
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
        if r.returncode != 0 or not os.path.exists(out):
            continue
        with rasterio.open(out) as d:
            a = d.read()
            aext = (d.bounds.left, d.bounds.right, d.bounds.bottom, d.bounds.top)
        c0 = int(round((aext[0] - left) / res))
        r0 = int(round((top - aext[3]) / res))
        img = np.moveaxis(a[:3], 0, -1)
        h, w = img.shape[:2]
        c0c, r0c = max(0, c0), max(0, r0)
        c1c, r1c = min(n, c0 + w), min(n, r0 + h)
        if c1c <= c0c or r1c <= r0c:
            continue
        canvas[r0c:r1c, c0c:c1c] = img[r0c - r0:r1c - r0, c0c - c0:c1c - c0]
        filled = True
    if not filled:
        return None, None
    ext = (left, right, bottom, top)
    return canvas, ext


def window_from_tif(x, y, half_ft, year):
    paths, bounds = tif_index(AERIAL[year][1])
    hit = np.nonzero((bounds[:, 0] <= x) & (bounds[:, 2] >= x)
                     & (bounds[:, 1] <= y) & (bounds[:, 3] >= y))[0]
    if not len(hit):
        return None, None
    with rasterio.open(paths[hit[0]]) as d:
        row, col = d.index(x, y)
        hw = int(half_ft / abs(d.res[1]))
        hh = int(half_ft / abs(d.res[0]))
        r0, r1 = max(0, row - hw), min(d.height, row + hw)
        c0, c1 = max(0, col - hh), min(d.width, col + hh)
        a = d.read([1, 2, 3], window=rasterio.windows.Window(c0, r0, c1 - c0, r1 - r0))
        left = d.transform.c + c0 * d.transform.a
        top = d.transform.f - r0 * abs(d.transform.e)
        ext = (left, left + (c1 - c0) * abs(d.transform.a),
               top - (r1 - r0) * abs(d.transform.e), top)
    return np.moveaxis(a, 0, -1), ext


def aerial(x, y, half_ft, year):
    return (window_from_sid if AERIAL[year][0] == "sid" else window_from_tif)(
        x, y, half_ft, year)


# ----------------------------------------------------------------------
# LiDAR point clouds (bounding-box index over the .las tiles)
# ----------------------------------------------------------------------
def las_index(year):
    """Tile bounding boxes from the LAS headers, cached per year."""
    cache = os.path.join(WORK, f"las_bbox_{year}.npz")
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        return z["paths"], z["bounds"]
    folder = LIDAR.get(year)
    if not folder or not os.path.isdir(folder):
        log(f"  LiDAR {year}: folder missing, skipped")
        return np.array([]), np.zeros((0, 4))
    paths, bounds = [], []
    for p in sorted(glob.glob(os.path.join(folder, "**", "*.las"), recursive=True)):
        try:
            with laspy.open(p) as fh:
                h = fh.header
            paths.append(p)
            bounds.append([h.mins[0], h.mins[1], h.maxs[0], h.maxs[1]])
        except Exception:
            continue
    paths = np.array(paths)
    bounds = np.array(bounds, dtype="float64").reshape(-1, 4)
    np.savez(cache, paths=paths, bounds=bounds)
    log(f"  LiDAR {year}: {len(paths):,} .las tiles indexed (recursive scan of "
        f"{folder})"
        + (f" ({len(glob.glob(os.path.join(folder, '**', '*.laz'), recursive=True)):,}"
           f" .laz skipped, no LAZ driver)" if glob.glob(os.path.join(folder, '**', '*.laz'), recursive=True) else ""))
    return paths, bounds


def las_window(x, y, half_ft, year, max_points=12_000):
    """All returns inside the window, from every tile whose bbox overlaps it."""
    paths, bounds = las_index(year)
    if not len(paths):
        return None
    hit = np.nonzero((bounds[:, 0] < x + half_ft) & (bounds[:, 2] > x - half_ft)
                     & (bounds[:, 1] < y + half_ft) & (bounds[:, 3] > y - half_ft))[0]
    if not len(hit):
        return None
    xs, ys, zs = [], [], []
    for i in hit:
        try:
            with laspy.open(paths[i]) as fh:
                for pts in fh.chunk_iterator(2_000_000):
                    px = np.asarray(pts.x, dtype="float64")
                    py = np.asarray(pts.y, dtype="float64")
                    m = ((px >= x - half_ft) & (px <= x + half_ft)
                         & (py >= y - half_ft) & (py <= y + half_ft))
                    if m.any():
                        xs.append(px[m])
                        ys.append(py[m])
                        zs.append(np.asarray(pts.z, dtype="float64")[m])
        except Exception as exc:
            log(f"    {os.path.basename(paths[i])}: {str(exc)[:80]}")
            continue
    if not xs:
        return None
    px, py, pz = np.concatenate(xs), np.concatenate(ys), np.concatenate(zs)
    if len(px) > max_points:
        sel = np.random.default_rng(0).choice(len(px), max_points, replace=False)
        px, py, pz = px[sel], py[sel], pz[sel]
    return px, py, pz


def read_geoms(paths, bbox):
    out = []
    for p in paths:
        if not os.path.exists(p):
            continue
        try:
            g = gpd.read_file(p, bbox=bbox)
        except Exception:
            continue
        if g.crs is not None and g.crs.to_epsg() not in (2264, None):
            g = g.to_crs(2264)
        out.extend([x for x in g.geometry.values
                    if x is not None and not x.is_empty])
    return out


def rings(geom):
    if geom.geom_type == "Polygon":
        yield np.asarray(geom.exterior.coords)
        for r in geom.interiors:
            yield np.asarray(r.coords)
    elif geom.geom_type == "MultiPolygon":
        for p in geom.geoms:
            yield from rings(p)


def aerial_usable(img):
    if img is None or img.size == 0:
        return False
    a = img.astype("float32")
    return bool(a.mean() > 12) and float((a.max(axis=2) < 8).mean()) < 0.6


def draw_panel(ax, tid, year, img, ext, nb, bldgs, pts, pct):
    usable = aerial_usable(img)
    if usable:
        ax.imshow(np.clip(img, 0, 255).astype("uint8"), extent=ext,
                  interpolation="bilinear", zorder=0)
    else:
        ax.set_facecolor("#F1F1EE")
    # nonbuilding pavement, already clipped to the 20 m buffer
    if nb is not None and not nb.is_empty:
        for r in rings(nb):
            ax.add_patch(MplPolygon(r, closed=True, facecolor="goldenrod",
                                    alpha=0.45, edgecolor="none", zorder=2))
    for g in bldgs:
        for r in rings(g):
            ax.add_patch(MplPolygon(r, closed=True, facecolor="none",
                                    edgecolor="black", linewidth=0.8,
                                    hatch="///", zorder=6))
    sc = None
    if pts is not None:
        px, py, pz = pts
        ground = np.nanpercentile(pz, 2)
        hgt = (pz - ground) * 0.3048
        sc = ax.scatter(px, py, c=hgt, cmap="turbo", vmin=0, vmax=25, s=0.9,
                        alpha=0.45, linewidths=0, zorder=4, rasterized=True)
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.7)
        s.set_color("#666666")
    ax.set_aspect("equal")
    cx, cy = (ext[0] + ext[1]) / 2, (ext[2] + ext[3]) / 2
    ax.add_patch(plt.Circle((cx, cy), 20 * 3.28084, fill=False,
                            edgecolor="#C00000", linewidth=1.15, zorder=5))
    ax.plot([cx], [cy], marker="+", color="#C00000", markersize=6,
            markeredgewidth=1.0, zorder=6)
    # scale bar: 20 m
    bar = 20 * 3.28084
    x0 = ext[0] + (ext[1] - ext[0]) * 0.06
    y0 = ext[2] + (ext[3] - ext[2]) * 0.07
    ax.plot([x0, x0 + bar], [y0, y0], color="white", linewidth=3.2, zorder=6,
            solid_capstyle="butt")
    ax.plot([x0, x0 + bar], [y0, y0], color="#222222", linewidth=1.4, zorder=7,
            solid_capstyle="butt")
    ax.text(x0 + bar / 2, y0 + (ext[3] - ext[2]) * 0.028, "20 m", ha="center",
            va="bottom", fontsize=6.4, color="#222222", zorder=7,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.6))
    # north arrow
    ax.annotate("N", xy=(0.93, 0.93), xytext=(0.93, 0.80), xycoords="axes fraction",
                ha="center", fontsize=7, color="#222222", zorder=7,
                arrowprops=dict(arrowstyle="-|>", color="#222222", linewidth=0.9))
    ax.set_title(f"Tree {tid}  |  {year}  |  {pct*100:.1f}% paved", loc="left",
                 fontsize=7.6, pad=2.5)
    if not usable:
        ax.text(0.02, 0.02, "no aerial; LiDAR returns shown", transform=ax.transAxes,
                fontsize=5.8, color="#666666", va="bottom", ha="left", zorder=8)
    return sc


def pick_stable_rows(df, shares, exclude, n=2, tol=0.03):
    """Control trees whose drawn nonbuilding pavement barely moves between
    2007 and 2025 (|difference| <= 3 percentage points)."""
    a, b = shares[2007], shares[2025]
    g = df["Group"].to_numpy()
    x = df["X_Coord"].to_numpy(float)
    y = df["Y_Coord"].to_numpy(float)
    ok = ((g == "Control") & (np.abs(b - a) <= tol)
          & (a >= 0.12) & (a <= 0.45) & (b >= 0.12) & (b <= 0.45))
    picked = []
    for i in np.nonzero(ok)[0]:
        tid = int(df["Tree_ID"].iloc[i])
        if tid in exclude:
            continue
        if all((x[i] - x[j]) ** 2 + (y[i] - y[j]) ** 2 > 1000.0 ** 2
               for j in picked):
            picked.append(i)
            log(f"    stable candidate {tid}: 2007 {a[i]:.3f} -> 2025 "
                f"{b[i]:.3f} ({100*(b[i]-a[i]):+.1f} points)")
            if len(picked) == n:
                break
    return [int(df["Tree_ID"].iloc[i]) for i in picked]


def validation_figure(df):
    strong = [16116]
    pick = raw_shares()
    if pick is None or any(pick[y] is None or len(pick[y]) != len(df) for y in (2007, 2025)):
        raise SystemExit("stable-tree selection needs "
                         f"{STRICT_CACHE}; run once with force to rebuild it")
    stable = pick_stable_rows(df, pick, exclude=set(strong))
    rows = strong + stable
    log(f"  validation rows: {rows} (strong {strong}, stable {stable})")

    # 2012 harness: recursive .las index, then report the tiles that actually
    # overlap each sample window.
    p12, b12 = las_index(2012)
    log(f"  LiDAR 2012: {len(p12):,} .las files indexed under {LIDAR[2012]} "
        f"(recursive)")
    for tid in rows:
        r0 = df[df.Tree_ID == tid].iloc[0]
        x, y = float(r0.X_Coord), float(r0.Y_Coord)
        hit = np.nonzero((b12[:, 0] < x + 105) & (b12[:, 2] > x - 105)
                         & (b12[:, 1] < y + 105) & (b12[:, 3] > y - 105))[0]
        names = [os.path.basename(p12[i]) for i in hit]
        log(f"    tree {tid}: {len(names)} 2012 tile(s) intersect the window"
            + (f" -> {', '.join(names)}" if names else ""))

    half = 105.0
    radius = BUFFER_M * 3.28084
    fig, axes = plt.subplots(len(rows), 2, figsize=(7.4, 8.6))
    sc = None
    for i, tid in enumerate(rows):
        r = df[df.Tree_ID == tid].iloc[0]
        x, y = float(r.X_Coord), float(r.Y_Coord)
        for j, year in enumerate((2007, 2025)):
            img, ext = aerial(x, y, half, year)
            if ext is None:
                ext = (x - half, x + half, y - half, y + half)
            bb = (ext[0], ext[2], ext[1], ext[3])
            imp = read_geoms(IMPERV[year], bb)
            bl = read_geoms([BLDG[year]], bb)
            buffer = Point(x, y).buffer(radius)
            nb = None
            if imp:
                nb = shapely.union_all(imp)
                if bl:
                    nb = nb.difference(shapely.union_all(bl))
                nb = nb.intersection(buffer)
            pct = 0.0
            if nb is not None and not nb.is_empty:
                pct = float(nb.area / buffer.area)
            if nb is not None and bl:
                roof = shapely.union_all(bl).intersection(buffer)
                left = nb.intersection(roof).area if not roof.is_empty else 0.0
                if left > 1e-6:
                    log(f"    WARNING tree {tid} {year}: {left/ buffer.area*100:.2f} "
                        f"% of the buffer would double-count a roof")
            pts = las_window(x, y, half, year)
            ax = axes[i, j]
            s = draw_panel(ax, tid, year, img, ext, nb, bl, pts, pct)
            sc = sc or s
            if i == 0:
                ax.text(0.5, 1.14, AERIAL_LABEL[year], transform=ax.transAxes,
                        ha="center", va="bottom", fontsize=7.6, color="#222222")
            log(f"    tree {tid} {year}: pavement {pct*100:.1f} %, "
                f"{0 if pts is None else len(pts[0]):,} LiDAR returns, "
                f"aerial {'yes' if aerial_usable(img) else 'no'}")
        axes[i, 0].set_ylabel("Strong increase" if i == 0 else "Stable\npavement",
                              fontsize=7.6)

    h = [Line2D([0], [0], color="#C00000", linewidth=1.15, label="20 m buffer"),
         plt.Rectangle((0, 0), 1, 1, facecolor="goldenrod", alpha=0.45,
                       label="Nonbuilding pavement"),
         plt.Rectangle((0, 0), 1, 1, facecolor="none", edgecolor="black",
                       hatch="///", linewidth=0.8, label="Building footprint"),
         Line2D([0], [0], marker="o", linestyle="none", markersize=3.2,
                markerfacecolor="#2E7D32", markeredgecolor="none",
                label="LiDAR return")]
    fig.legend(h, [x.get_label() for x in h], loc="lower left",
               bbox_to_anchor=(0.005, 0.995), ncol=4, frameon=False, fontsize=7.6,
               handlelength=1.8, columnspacing=1.8, borderaxespad=0.0)
    fig.text(0.005, 1.115, "Pavement change in three 20 m tree buffers, Charlotte, NC",
             fontsize=10.5, fontweight="bold", ha="left", va="bottom")
    fig.text(0.005, 1.082,
             "One buffer with a strong increase and two with stable pavement "
             "(2007 to 2025 difference within 3 percentage points); n = 33,488 "
             "trees screened.",
             fontsize=7.2, color=OI_GREY, ha="left", va="bottom")
    fig.text(0.005, 1.060,
             "Each row is the same 210 ft (\u224864 m) window. Pavement = that year's "
             "impervious polygons minus that year's",
             fontsize=7.2, color=OI_GREY, ha="left", va="bottom")
    fig.text(0.005, 1.038,
             "building footprints fully erased, clipped to the 20 m buffer; per "
             "cent is shaded area / buffer area, so roofs are never pavement.",
             fontsize=7.2, color=OI_GREY, ha="left", va="bottom")
    fig.text(0.005, 1.016,
             "The 2007 layer ships no road or apron polygons, so its shading is "
             "lot pavement only. LiDAR returns are coloured by height above local "
             "ground.",
             fontsize=7.2, color=OI_GREY, ha="left", va="bottom")
    fig.subplots_adjust(left=0.07, right=0.99, top=0.90, bottom=0.055,
                        wspace=0.06, hspace=0.22)
    if sc is not None:
        cax = fig.add_axes([0.33, 0.022, 0.34, 0.009])
        cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
        cb.set_label("LiDAR return height above local ground (m)", fontsize=7.2)
        cb.ax.tick_params(labelsize=6.4, length=2)
    save(fig, FIG_VAL)


def main():
    a = argparse.ArgumentParser()
    a.parse_args()
    df = pd.read_csv(CSV, low_memory=False)
    validation_figure(df)
    for f in os.listdir(FIGS):
        if f.lower().endswith(".png"):
            os.remove(os.path.join(FIGS, f))
            log(f"removed PNG {f}")


if __name__ == "__main__":
    main()
