#!/usr/bin/env python3
"""Root-zone pavement and total impervious cover, Control vs Treated, Charlotte
NC, impervious-product years 2007, 2012, 2017, 2023 and 2025.

This one script regenerates every pavement-trajectory product:

  data_tables/step1_3_pavement_series_2025.csv              per-stem shares
  data_tables/step1_3_pavement_trajectory_summary_2025.csv  mean, SE, n
  figures_rse/step1_3_pavement_trajectory_2007_2025.jpg     300 dpi figure

Method notes
------------
* Stems come from Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp; every
  share is the intersection of that year's municipal impervious polygons with a
  20 m circle around the stem, divided by the circle area.  EPSG:2264 is in US
  survey feet, so the radius is 20 / 0.3048 = 65.62 ft and the circle is
  1,256.64 m2 (13,527 ft2).
* Class basis.  The five impervious products do not carry the same classes:
  2007 and 2012 ship Non-Single-Family + SingleFamily, 2017 Commercial +
  Impervious Surface Other + SingleFamily, 2023 the same plus a small apron
  layer, 2025 Commercial + RightOfWay + SingleFamily.  "Other" is not a parcel
  class: it is 31.7 sq mi of long thin corridors (0.046 of a 20 m buffer) and
  RightOfWay is the same network (35.1 sq mi), while the 2023 apron is 1.7
  sq mi.  A series that adds a road class in one year steps without any paving
  having happened, so both plotted series use the PARCEL classes only
  (Non-Single-Family / Commercial + Single-Family, the pair present in all
  five products) and the road class is excluded from both.  Its contribution
  is measured and stored, never silently dropped.
* Building mask.  The footprint layers also differ: Control buffers hold 0.1 %
  building cover in the 2017 layer against 3.0 % in 2023, so "impervious minus
  that year's buildings" moves whenever the layer, not the ground, changes.
  One fixed mask - the union of all five footprint layers - is subtracted from
  every year, so a change in nonbuilding pavement can only come from the
  impervious layer.  Roofs are therefore never counted as pavement.
* Group and matching follow step1_3_svf_trajectory_2002_2025.py: Control =
  crown diameter within 0.010 ft of its 2002 value in every interval, Treated =
  a rise above 0.010 ft in at least one interval; Control drops only stems
  whose buffer gains more than 0.05 footprint cover between 2017 and 2023
  (signed test), and every Treated stem is paired 1:1 with a Control stem on
  log 2002 height and log 2002 crown area at a caliper of 0.50 pooled SD, no
  replacement.
* All arithmetic is signed.  No abs(), no modulus, no imputation, no invented
  polygon, and no tree is dropped for having no pavement in a year.

Run:  cd ravi1 && python codes/step1_3_pavement_trajectory_2007_2025.py
"""
import os
import gc
import json
import time
import hashlib
import textwrap
import argparse

import numpy as np
import pandas as pd
import geopandas as gpd
import pyogrio
import shapely
from shapely import STRtree
from shapely.geometry import Point
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator

FW = r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results"
DATA = r"H:\MYPHDRESEARCHDATA"
TABLES = r"H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables"
FIGS = r"H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse"
MASTER = os.path.join(FW, "Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp")
HARM = os.path.join(TABLES, "Charlotte_Cohort_2002_2025_Harmonized.csv")

T_SERIES = os.path.join(TABLES, "step1_3_pavement_series_2025.csv")
T_SUMMARY = os.path.join(TABLES, "step1_3_pavement_trajectory_summary_2025.csv")
META = os.path.join(TABLES, "_step13_pavement_meta.json")
CACHE = os.path.join(TABLES, "_step13_work")
os.makedirs(CACHE, exist_ok=True)
FIG = os.path.join(FIGS, "step1_3_pavement_trajectory_2007_2025.jpg")

YEARS = [2007, 2012, 2017, 2023, 2025]

D07 = r"D:\2007_ImperviousSurface_Incomplete"
D12 = r"D:\2012_ImperviousSurface_Incomplete"
D17 = r"D:\2017_ImperviousSurface_Complete"
D23 = r"D:\2023_ImperviousSurface_Complete"
D25 = r"D:\2025_ImperviousSurface_Complete"

# classes that make up the comparable parcel basis
PARCEL = {
    2007: [D07 + r"\Impervious_NSF_2007.shp",
           D07 + r"\Impervious_SingleFamily_2007.shp"],
    2012: [D12 + r"\ImperviousSurface_NSF_2012.shp",
           D12 + r"\Impervious_SingleFamily_2012.shp"],
    2017: [D17 + r"\commercial_imp_20171221.shp",
           D17 + r"\singlefamily_imp_20171221.shp"],
    2023: [D23 + r"\Commercial_Impervious_20240102\Commercial_Impervious.shp",
           D23 + r"\Singlefamily_Impervious_20240102\Singlefamily_Impervious.shp"],
    2025: [D25 + r"\Impervious_Commercial_py_20260105"
           r"\Impervious_Commercial_py_20260105.shp",
           D25 + r"\Impervious_SingleFamily_py_20260105"
           r"\Impervious_SingleFamily_py_20260105.shp"],
}
# Road / right-of-way, carried by the later products only -> measured, not
# plotted.  2017 and 2023 call it "Impervious Surface Other" (31.7 and
# 34.2 sq mi of long thin corridors, 0.046 and 0.050 of a 20 m buffer); the
# 2023 apron layer adds 1.7 sq mi and 0.002 of the buffer; 2025 calls the same
# network RightOfWay.  2007 and 2012 ship no equivalent class at all.
RIGHT_OF_WAY = {
    2007: [],
    2012: [],
    2017: [D17 + r"\Impervious_Surface_Other_20171221.shp"],
    2023: [D23 + r"\Impervious_ROWApron_Polygon_20240102"
           r"\Impervious_ROWApron_Polygon.shp",
           D23 + r"\Impervious_Surface_Other_20240102\Impervious_Surface_Other.shp"],
    2025: [D25 + r"\Impervious_RightOfWay_py_20260105"
           r"\Impervious_RightOfWay_py_20260105.shp"],
}
BUILDINGS = {
    2007: os.path.join(DATA, "Charlotte_Buildings_2007", "Charlotte_Buildings_2007.shp"),
    2012: os.path.join(DATA, "Charlotte_Buildings_2012", "Charlotte_Buildings_2012.shp"),
    2017: os.path.join(DATA, "Charlotte_Buildings_2017", "Charlotte_Buildings_2017.shp"),
    2023: os.path.join(DATA, "Charlotte_Buildings_2023", "Charlotte_Buildings_2023.shp"),
    2025: os.path.join(DATA, "Charlotte_Buildings_2025", "Charlotte_Buildings_2025.shp"),
}

BUFFER_M = 20.0
FT_PER_M = 3.28084
BUFFER_FT = BUFFER_M * FT_PER_M                    # 65.6168 ft
BUFFER_FT2 = np.pi * BUFFER_FT ** 2                # 13,527.3 ft2
BUFFER_M2 = BUFFER_FT2 * 0.09290304                # 1,256.64 m2
GROUP_THRESHOLD = 0.010
CALIPER = 0.50
JUMP = 0.05
FLAT_TOL = 5e-5          # a step smaller than this is reported as flat

COLOR = {"Control": "#24527a", "Treated": "#c4511e"}
MARK = {"Control": "o", "Treated": "s"}


def log(m):
    print(m, flush=True)


# ----------------------------------------------------------------------
# cohort, groups, matching
# ----------------------------------------------------------------------
def cohort():
    g = pyogrio.read_dataframe(MASTER, columns=["Tree_ID", "height_ft", "area_sqft"])
    g = g.drop_duplicates("Tree_ID").reset_index(drop=True)
    g["X_Coord"] = g.geometry.centroid.x
    g["Y_Coord"] = g.geometry.centroid.y
    g["height_ft"] = pd.to_numeric(g["height_ft"], errors="coerce")
    g["area_sqft"] = pd.to_numeric(g["area_sqft"], errors="coerce")

    head = pd.read_csv(HARM, nrows=0)
    dd_cols = [c for c in head.columns if c.startswith("dD_")]
    h = pd.read_csv(HARM, usecols=["Tree_ID"] + dd_cols, low_memory=False
                    ).drop_duplicates("Tree_ID")
    dd = h[dd_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    h["Group"] = np.where(dd.abs().max(axis=1) <= GROUP_THRESHOLD, "Control",
                          np.where(dd.max(axis=1) > GROUP_THRESHOLD, "Treated",
                                   "Intermediate"))
    df = g[["Tree_ID", "height_ft", "area_sqft", "X_Coord", "Y_Coord", "geometry"]]
    df = df.merge(h[["Tree_ID", "Group"]], on="Tree_ID", how="inner")
    df = df[df.Group.isin(["Control", "Treated"])].reset_index(drop=True)
    df["row0"] = np.arange(len(df))          # keeps mask arrays aligned later
    log(f"cohort: {len(df):,} stems with a group "
        f"({int((df.Group == 'Control').sum()):,} Control, "
        f"{int((df.Group == 'Treated').sum()):,} Treated)")
    return df


def building_cover(df):
    """Per-stem footprint share for each layer, and the union mask geometry."""
    pts = gpd.GeoSeries(df.geometry.centroid.values, crs=2264)
    buf = gpd.GeoDataFrame({"bid": np.arange(len(df))},
                           geometry=pts.buffer(BUFFER_FT).values, crs=2264)
    buf_area = buf.geometry.area.to_numpy()
    bbox = tuple(buf.total_bounds)
    parts = []
    for y in YEARS:
        b = gpd.read_file(BUILDINGS[y], bbox=bbox, engine="pyogrio", columns=[])
        if b.crs is None:
            b = b.set_crs(2264, allow_override=True)
        elif b.crs.to_epsg() != 2264:
            b = b.to_crs(2264)
        cut = gpd.overlay(buf[["bid", "geometry"]], b[["geometry"]],
                          how="intersection", keep_geom_type=True)
        cut = cut[["bid", "geometry"]].assign(yr=y)
        parts.append(cut)
        log(f"  footprints {y}: {len(b):,} in view, {len(cut):,} clipped pieces")
        del b, cut
        gc.collect()
    inter = gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), crs=2264)
    del parts
    gc.collect()
    inter["a"] = inter.geometry.area
    cv = (inter.groupby(["bid", "yr"])["a"].sum().unstack("yr")
          .reindex(range(len(df))).fillna(0.0))
    for y in YEARS:
        df[f"bldg_cover_{y}"] = cv[y].clip(lower=0.0).to_numpy() / buf_area

    mask = inter.dissolve(by="bid").geometry.reindex(range(len(df)))
    mask = mask.where(mask.notna(), shapely.Polygon())
    log(f"  fixed building mask (union of all five layers): mean cover "
        f"{np.mean(mask.area.to_numpy() / buf_area):.4f}")
    return df, np.asarray(mask.values, dtype=object), buf_area


def match(df):
    jump = (df.bldg_cover_2023 - df.bldg_cover_2017) > JUMP     # signed
    n_pool = {g: int((df.Group == g).sum()) for g in ("Control", "Treated")}
    n_jump = int((jump & (df.Group == "Control")).sum())
    df = df[(~jump) | (df.Group == "Treated")].reset_index(drop=True)
    log(f"Control pool {n_pool['Control']:,}: {n_jump:,} stems whose 20 m buffer "
        f"gains more than {JUMP:.2f} footprint cover 2017->2023 removed, "
        f"{n_pool['Control'] - n_jump:,} kept; Treated pool "
        f"{n_pool['Treated']:,} kept in full")

    ctl = df[(df.Group == "Control") & df.height_ft.gt(0) & df.area_sqft.gt(0)
             ].sort_values("Tree_ID").reset_index(drop=True)
    trt = df[(df.Group == "Treated") & df.height_ft.gt(0) & df.area_sqft.gt(0)
             ].sort_values("Tree_ID").reset_index(drop=True)

    def z(d):
        return np.c_[np.log(d.height_ft.to_numpy()), np.log(d.area_sqft.to_numpy())]

    Zc, Zt = z(ctl), z(trt)
    pooled = np.sqrt((Zc.var(axis=0, ddof=1) + Zt.var(axis=0, ddof=1)) / 2.0)
    Zc = (Zc - Zt.mean(axis=0)) / pooled
    Zt = (Zt - Zt.mean(axis=0)) / pooled

    d, j = cKDTree(Zc).query(Zt, k=min(60, len(Zc)))
    taken = np.zeros(len(Zc), dtype=bool)
    pick = np.full(len(Zt), -1, dtype=int)
    for i in range(len(Zt)):
        for dist, jj in zip(d[i], j[i]):
            if dist > CALIPER:
                break
            if not taken[jj]:
                taken[jj] = True
                pick[i] = jj
                break
    ok = pick >= 0
    # select by Tree_ID: ctl and trt are separately reset frames, so their
    # positional indices say nothing about df and would collide
    keep = np.r_[ctl.Tree_ID.to_numpy()[pick[ok]], trt.Tree_ID.to_numpy()[ok]]
    df = df[df.Tree_ID.isin(keep)].reset_index(drop=True)
    assert df.Tree_ID.is_unique, "a stem is in both groups"
    assert len(df) == len(keep), "selection lost a matched stem"
    n = df.Group.value_counts().to_dict()
    log(f"matched 1:1 on log 2002 height and log 2002 crown area at caliper "
        f"{CALIPER} pooled SD: Control {n.get('Control', 0):,}, "
        f"Treated {n.get('Treated', 0):,} ({int((~ok).sum()):,} Treated unmatched)")
    return df, n_pool, n_jump


# ----------------------------------------------------------------------
# per-year impervious shares
# ----------------------------------------------------------------------
def read_polys(paths):
    parts = []
    for p in paths:
        g = gpd.read_file(p, engine="pyogrio", columns=[])
        if g.crs is not None and g.crs.to_epsg() != 2264:
            g = g.to_crs(2264)
        geoms = np.asarray(g.geometry.values, dtype=object)
        bad = ~shapely.is_valid(geoms)
        if bad.any():
            geoms = geoms.copy()
            geoms[bad] = shapely.make_valid(geoms[bad])
            log(f"  repaired {int(bad.sum()):,} invalid polygons in "
                f"{os.path.basename(p)}")
        parts.append(geoms)
        del g
    return np.concatenate(parts)


def cache_path(y):
    return os.path.join(CACHE, f"pave_shares_{y}.npz")


def fingerprint(df):
    h = hashlib.md5(np.sort(df.Tree_ID.to_numpy()).tobytes()).hexdigest()[:10]
    return f"{len(df)}-{h}"


def shares(df, mask_geom, buf_area, force=False):
    n = len(df)
    fp = fingerprint(df)
    circles = shapely.buffer(
        shapely.points(df.X_Coord.to_numpy(float), df.Y_Coord.to_numpy(float)),
        BUFFER_FT, quad_segs=48)
    area = buf_area
    out = {}
    for y in YEARS:
        t0 = time.time()
        if os.path.exists(cache_path(y)) and not force:
            z = np.load(cache_path(y), allow_pickle=False)
            if str(z["fp"]) == fp:
                out[y] = {k: z[k] for k in ("lot", "row", "tot", "pav", "roof")}
                log(f"  {y}: cached ({cache_path(y)})")
                continue
            log(f"  {y}: cache is for another cohort, recomputing")
        lot = read_polys(PARCEL[y])
        tl = STRtree(lot)
        row = read_polys(RIGHT_OF_WAY[y]) if RIGHT_OF_WAY[y] else np.array([])
        tr = STRtree(row) if len(row) else None

        p_lot = np.zeros(n)
        p_row = np.zeros(n)
        p_tot = np.zeros(n)
        p_pav = np.zeros(n)
        p_roof = np.zeros(n)
        for i in range(n):
            c = circles[i]
            gl = None
            hit = tl.query(c)
            if len(hit):
                gl = shapely.union_all(shapely.intersection(lot[hit], c))
                if not gl.is_empty:
                    p_lot[i] = gl.area / area[i]
            gw = None
            if tr is not None:
                hit = tr.query(c)
                if len(hit):
                    gw = shapely.union_all(shapely.intersection(row[hit], c))
                    if not gw.is_empty:
                        p_row[i] = gw.area / area[i]
            if gl is not None and not gl.is_empty:
                if gw is not None and not gw.is_empty:
                    p_tot[i] = shapely.union(gl, gw).area / area[i]
                else:
                    p_tot[i] = p_lot[i]
            elif gw is not None and not gw.is_empty:
                p_tot[i] = p_row[i]
            if gl is not None and not gl.is_empty:
                m = mask_geom[i]
                if m is not None and not m.is_empty:
                    p_roof[i] = gl.intersection(m).area / area[i]
                p_pav[i] = p_lot[i] - p_roof[i]
        out[y] = dict(lot=np.clip(p_lot, 0.0, 1.0), row=np.clip(p_row, 0.0, 1.0),
                      tot=np.clip(p_tot, 0.0, 1.0), pav=np.clip(p_pav, 0.0, 1.0),
                      roof=np.clip(p_roof, 0.0, 1.0))
        np.savez_compressed(cache_path(y), fp=np.array(fp), **out[y])
        log(f"  {y}: {len(lot):,} parcel + {len(row):,} right-of-way polygons; "
            f"mean parcel {out[y]['lot'].mean():.4f}, right-of-way "
            f"{out[y]['row'].mean():.4f}, all classes {out[y]['tot'].mean():.4f}, "
            f"nonbuilding {out[y]['pav'].mean():.4f}, roofs on pavement "
            f"{out[y]['roof'].mean():.4f}, buffers with no parcel polygon "
            f"{int((out[y]['lot'] <= 1e-9).sum()):,} ({time.time() - t0:.0f} s)")
        del lot, row, tl, tr
        gc.collect()
    return out


def write_tables(df, comp):
    tab = df[["Tree_ID", "Group", "height_ft", "area_sqft", "X_Coord", "Y_Coord",
              "bldg_cover_2017", "bldg_cover_2023"]].copy()
    for y in YEARS:
        tab[f"pct_pavement_{y}"] = comp[y]["pav"]
        tab[f"pct_impervious_parcel_{y}"] = comp[y]["lot"]
        tab[f"pct_impervious_row_{y}"] = comp[y]["row"]
        tab[f"pct_impervious_all_{y}"] = comp[y]["tot"]
        tab[f"pct_roof_{y}"] = comp[y]["roof"]
    tab["delta_pavement_2007_2025"] = comp[2025]["pav"] - comp[2007]["pav"]
    tab["delta_parcel_2007_2025"] = comp[2025]["lot"] - comp[2007]["lot"]
    tab["buffer_m2"] = BUFFER_M2
    tab.to_csv(T_SERIES, index=False, encoding="utf-8")
    log(f"table: {T_SERIES} ({len(tab):,} rows)")

    s = summarise(tab)
    s.to_csv(T_SUMMARY, index=False, encoding="utf-8")
    log(f"table: {T_SUMMARY} ({len(s)} rows)")
    return s, tab


def summarise(tab):
    rows = []
    for g in ("Control", "Treated"):
        for y in YEARS:
            m = (tab.Group == g).to_numpy()
            rec = {"Group": g, "Year": y, "n": int(m.sum())}
            for key, name in (("pct_pavement", "nonbuilding"),
                              ("pct_impervious_parcel", "parcel_impervious"),
                              ("pct_impervious_all", "all_classes_impervious"),
                              ("pct_impervious_row", "right_of_way")):
                v = pd.to_numeric(tab.loc[m, f"{key}_{y}"], errors="coerce").to_numpy()
                rec[f"mean_{name}"] = float(v.mean())
                rec[f"se_{name}"] = float(v.std(ddof=1) / np.sqrt(len(v)))
                rec[f"median_{name}"] = float(np.median(v))
            rows.append(rec)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# figure
# ----------------------------------------------------------------------
def step_word(d):
    """Signed step in words.  No abs(): both bounds are written out."""
    if -FLAT_TOL < d < FLAT_TOL:
        return "flat"
    return "increase" if d > 0.0 else "decrease"


def report_steps(summary):
    s = summary.set_index(["Group", "Year"])
    n = int(summary.n.iloc[0])
    log("")
    log(f"exact group means, share of the 20 m buffer (n = {n:,} per group)")
    log(f"{'series':<34}{'2017':>9}{'2023':>9}{'2025':>9}"
        f"{'d 2017-2023':>13}{'':>3}{'step':<9}"
        f"{'d 2023-2025':>13}{'':>3}{'step'}")
    for g, key, name in (("Control", "nonbuilding", "Control nonbuilding pavement"),
                         ("Control", "parcel_impervious", "Control total impervious"),
                         ("Treated", "nonbuilding", "Treated nonbuilding pavement"),
                         ("Treated", "parcel_impervious", "Treated total impervious")):
        v = {y: float(s.loc[(g, y), f"mean_{key}"]) for y in (2017, 2023, 2025)}
        d1, d2 = v[2023] - v[2017], v[2025] - v[2023]
        log(f"{name:<34}{v[2017]:>9.4f}{v[2023]:>9.4f}{v[2025]:>9.4f}"
            f"{d1:>+13.5f}{'':>3}{step_word(d1):<9}"
            f"{d2:>+13.5f}{'':>3}{step_word(d2)}")
    log(f"(a step under {FLAT_TOL:.5f} is reported as flat; all values signed)")


def figure(summary, n, lines):
    plt.rcParams.update({"font.size": 11, "figure.dpi": 300, "savefig.dpi": 300})
    W, H = 12.4, 8.4
    fig = plt.figure(figsize=(W, H))
    fs = 6.8
    line_frac = fs * 1.45 / 72.0 / H          # one caption line, figure fraction
    # The caption is anchored at 0.010 and grows upward, so its top sits at
    # 0.012 + len(lines) * line_frac.  A further 0.100 of the figure height
    # (about 60 pt here) is held back between that top and the axes, which is
    # more than the tick labels and the x-axis label need: the caption can
    # never touch the axis label.
    bottom = 0.012 + len(lines) * line_frac + 0.100
    top = 0.845
    ax = fig.add_axes([0.055, bottom, 0.685, top - bottom])
    series = [("nonbuilding", "-", 2.1, "pavement"),
              ("parcel_impervious", "--", 1.9, "impervious")]
    lab = {"nonbuilding": "nonbuilding pavement (solid)",
           "parcel_impervious": "total impervious (dashed)"}
    for g in ("Control", "Treated"):
        for key, ls, lw, _ in series:
            s = summary[summary.Group == g].set_index("Year").loc[YEARS]
            ax.errorbar(YEARS, s[f"mean_{key}"], yerr=s[f"se_{key}"],
                        color=COLOR[g], linestyle=ls, linewidth=lw,
                        marker=MARK[g], markersize=6.5 if ls == "-" else 5.5,
                        markerfacecolor=COLOR[g] if ls == "-" else "white",
                        markeredgecolor=COLOR[g], markeredgewidth=1.4,
                        elinewidth=0.9, capsize=3, capthick=0.9, zorder=4,
                        label=f"{g} (n = {n[g]:,}) \u2013 {lab[key]}")
    ax.set_xlim(2004.0, 2028.0)
    ax.set_ylim(0.0, summary[["mean_nonbuilding", "mean_parcel_impervious"]]
                .to_numpy().max() * 1.22)
    ax.set_xticks(YEARS)
    ax.xaxis.set_major_locator(FixedLocator(YEARS))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel("Impervious-product / LiDAR flight year", labelpad=8)
    ax.set_ylabel("Share of the 20 m root-zone buffer")
    ax.grid(axis="y", color="#E5E5E5", linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.legend(*ax.get_legend_handles_labels(), loc="upper left",
               bbox_to_anchor=(0.055, 0.938), ncol=2, frameon=False,
               fontsize=9.2, handlelength=3.4, columnspacing=1.8,
               handletextpad=0.7, borderaxespad=0.0)
    fig.text(0.012, 0.985, "Root-zone pavement and total impervious cover, "
             "Control vs. Treated trees, Charlotte, NC", fontsize=13,
             fontweight="bold", ha="left", va="top")

    # every plotted mean, printed on the figure itself, plus the signed step
    # change across 2017-2023 and 2023-2025, so no step has to be read by eye
    s = summary.set_index(["Group", "Year"])
    cols = (("Control", "nonbuilding"), ("Control", "parcel_impervious"),
            ("Treated", "nonbuilding"), ("Treated", "parcel_impervious"))

    def mv(k, y):
        return float(s.loc[(k[0], y), f"mean_{k[1]}"])

    rows = [f"{'Year':<8}" + "".join(f"{h:>10}" for h in
                                     ("Ctl pav", "Ctl imp", "Trt pav", "Trt imp"))]
    for y in YEARS:
        rows.append(f"{y:<8}" + "".join(f"{mv(k, y):>10.4f}" for k in cols))
    rows.append("")
    rows.append(f"{'Change':<28}{'2017-23':>10}{'2023-25':>10}")
    for g, short in (("Control", "Ctl"), ("Treated", "Trt")):
        for key, nm in (("nonbuilding", "pavement"),
                        ("parcel_impervious", "total")):
            d1 = mv((g, key), 2023) - mv((g, key), 2017)
            d2 = mv((g, key), 2025) - mv((g, key), 2023)
            rows.append(f"{short + ' ' + nm:<28}{d1:>+10.5f}{d2:>+10.5f}")
    vp = fig.add_axes([0.750, bottom, 0.245, top - bottom])
    vp.axis("off")
    tx = 7.0
    step = tx * 1.42 / 72.0 / ((top - bottom) * H)   # one table line, axes frac
    vp.text(0.0, 1.0, "Exact mean share of the buffer", fontsize=8.2,
            fontweight="bold", color="#333333", ha="left", va="top")
    vp.text(0.0, 0.960, "\n".join(rows), fontsize=tx, family="DejaVu Sans Mono",
            color="#222222", ha="left", va="top", linespacing=1.42)
    vp.text(0.0, 0.960 - len(rows) * step - 0.020,
            "Signed change; a step under 0.00005 reads as flat.\n"
            "pav = nonbuilding pavement, imp = total impervious",
            fontsize=6.6, color="#666666", ha="left", va="top", linespacing=1.5)

    fig.text(0.012, 0.010, "\n".join(lines), fontsize=fs, color="#555555",
             va="bottom", ha="left", linespacing=1.45)
    fig.savefig(FIG, dpi=300, format="jpg", bbox_inches="tight",
                facecolor="white", pil_kwargs={"quality": 95})
    plt.close(fig)


def caption(tab, summary, n, n_pool, n_jump):
    b17 = tab.loc[tab.Group == "Treated", "bldg_cover_2017"].mean()
    b23 = tab.loc[tab.Group == "Treated", "bldg_cover_2023"].mean()
    c17 = tab.loc[tab.Group == "Control", "bldg_cover_2017"].mean()
    row = {y: float(summary.loc[summary.Year == y, "mean_right_of_way"].mean())
           for y in (2017, 2023, 2025)}
    same = {g: 100.0 * float(np.isclose(tab.loc[tab.Group == g, "pct_pavement_2025"],
                                       tab.loc[tab.Group == g, "pct_pavement_2023"],
                                       atol=1e-9).mean())
            for g in ("Control", "Treated")}
    paras = [
        f"{n['Control']:,} Control and {n['Treated']:,} Treated stems, paired 1:1 on log 2002 "
        f"height and log 2002 crown area (caliper 0.50 pooled SD, no replacement). Control = "
        f"crown diameter within 0.010 ft of its 2002 value in every interval, Treated = a rise "
        f"above that in at least one; Control drops only the {n_jump:,} of {n_pool['Control']:,} "
        f"stems whose 20 m buffer gains more than 0.05 footprint cover from 2017 to 2023.",
        f"Points are group means over a 20 m buffer (1,256.64 m\u00b2), bars \u00b11 SE; a buffer "
        f"that intersects no polygon is 0.0 and no stem is dropped; every plotted mean and "
        f"both step changes are tabulated at right. Both lines use only the "
        f"parcel classes all five products carry (non-single-family / commercial plus "
        f"single-family): the road and right-of-way class appears only from 2017 "
        f"({row[2017]:.3f}, {row[2023]:.3f} and {row[2025]:.3f} of the buffer) and is excluded "
        f"from both, since adding it would step the curve on an inventory change, not on paving.",
        "Nonbuilding pavement subtracts one fixed mask, the union of all five footprint layers, "
        "from every year. Subtracting each year's own layer instead moves the line with the "
        f"layer's completeness: Treated cover is {b17:.3f} in the 2017 layer against {b23:.3f} "
        "in 2023, which is what made Treated nonbuilding pavement fall across that step in the "
        "earlier figure while total impervious rose. Roofs are therefore never pavement, and "
        f"Control buffers hold almost none ({c17:.4f} mean), so there the two Control lines "
        "coincide.",
        f"2007 and 2012 digitise less parcel pavement per buffer, and the 2025 product returns "
        f"the 2023 pavement share in {same['Control']:.0f} % of Control and {same['Treated']:.0f} % "
        f"of Treated buffers: the within-year contrast, not the raw rise, is the comparable "
        f"quantity. Nothing is imputed, copied or invented, and all arithmetic is signed.",
    ]
    lines = []
    for p in paras:
        lines += textwrap.wrap(p, 138)
    return lines


def cleanup():
    for f in sorted(os.listdir(FIGS)):
        low = f.lower()
        if not low.startswith("step1_3_pavement"):
            continue
        if low.endswith(".png") or (low.startswith("step1_3_pavement_trajectory")
                                    and f != os.path.basename(FIG)):
            os.remove(os.path.join(FIGS, f))
            log(f"removed {f}")


def check_inputs():
    missing = [p for y in YEARS for p in PARCEL[y] + RIGHT_OF_WAY[y] + [BUILDINGS[y]]
               if not os.path.exists(p)]
    if missing:
        raise SystemExit(
            "missing source layers (drive not mounted?):\n  "
            + "\n  ".join(missing)
            + "\nReconnect the drive that holds the impervious products and rerun.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--redraw", action="store_true",
                    help="redraw the figure and summary from the saved series "
                         "table instead of recomputing every buffer")
    a = ap.parse_args()
    if a.redraw:
        tab = pd.read_csv(T_SERIES, low_memory=False)
        meta = json.load(open(META))
        summary = summarise(tab)
        summary.to_csv(T_SUMMARY, index=False, encoding="utf-8")
        report_steps(summary)
        figure(summary, meta["n"], caption(tab, summary, meta["n"],
                                          meta["n_pool"], meta["n_jump"]))
        cleanup()
        print("figure:", FIG)
        return

    check_inputs()
    df = cohort()
    df, mask_geom, buf_area = building_cover(df)
    df, n_pool, n_jump = match(df)
    # the mask and buffer areas were built on the full cohort: re-index them
    # to the matched rows, or every stem would be given another stem's roofs
    r0 = df.row0.to_numpy()
    assert len(np.unique(r0)) == len(r0), "row0 is not unique"
    comp = shares(df, mask_geom[r0], buf_area[r0])
    summary, tab = write_tables(df, comp)
    n = {k: int(v) for k, v in df.Group.value_counts().to_dict().items()}
    json.dump({"n": n, "n_pool": n_pool, "n_jump": n_jump}, open(META, "w"))
    report_steps(summary)
    figure(summary, n, caption(tab, summary, n, n_pool, n_jump))
    cleanup()
    print(summary.pivot(index="Year", columns="Group",
                        values="mean_nonbuilding").round(4))
    print(summary.pivot(index="Year", columns="Group",
                        values="mean_parcel_impervious").round(4))
    print("figure:", FIG)


if __name__ == "__main__":
    main()
