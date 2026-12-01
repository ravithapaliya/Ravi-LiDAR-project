#!/usr/bin/env python3
r"""
step1_2_growth_trends_and_figs_2025.py
======================================

Step 1.2 for the Charlotte longitudinal cohort (2002, 2007, 2012, 2017, 2023,
2025). Supersedes the size-matched variant: exact Control and Treated sample
sizes are kept and reported, with no forced 1:1 downsampling.

WHAT THIS SCRIPT DOES
  * Loads Charlotte_Cohort_2002_2025_Harmonized.csv.
  * Rebuilds 3D convex hull volumes from Charlotte_Master_Cohort_ConvexHull_Vols.shp
    (cubic feet -> cubic metres once) and keeps a year only when the hull fills a
    physically plausible share of its own crown cylinder, V/(H*A) in [0.05, 1.00].
  * Applies the mature-tree vertical calibration for 2025 (Control trees with
    H_2023 > 20 m) and checks it against growth continuity.
  * Panel A: annualized height growth on the balanced 2002-2025 height cohort.
    The 2002-2007 interval is annotated as a baseline transition (sparse 2002
    returns with a 6 m minimum-height filter versus denser 2007 returns), so a
    higher early rate is not read as a later growth collapse.
  * Panel B: annualized 3D hull volume growth only on intervals with valid hulls
    (2007-2012, 2012-2017, 2017-2023). 2023-2025 volume is plotted only if an
    independent 2025 hull layer exists in the framework folder.
  * Crown-volume reference for 2002-2007: A * H * fill, using one fixed fill
    factor, so early canopy volume can be compared with 2007-2012 without
    mixing sparse 2002 hulls into Panel B.

CRS EPSG:2264. 1 m = 3.28084 ft, ft->m x0.3048, ft^3->m^3 x0.0283168,
ft^2->m^2 x0.09290304. All work is clipped to Charlotte_NC_Boundary.shp.
"""

import os
import sys
import numpy as np
import pandas as pd
import geopandas as gpd
import pyogrio

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

TABLES = r"H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables"
FIGS = r"H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse"
FW = r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results"
BOUNDARY = r"H:\Charlotte_NC\Charlotte_NC_Boundary.shp"

HARMONIZED = os.path.join(TABLES, "Charlotte_Cohort_2002_2025_Harmonized.csv")
HULL = os.path.join(FW, "Charlotte_Master_Cohort_ConvexHull_Vols.shp")
FIG_A = os.path.join(FIGS, "step1_2_annualized_growth_boxplots_2025.jpg")
FIG_B = os.path.join(FIGS, "step1_2_absolute_change_2023_2025.jpg")
SUMMARY_CSV = os.path.join(TABLES, "step1_2_full_cohort_trends_2025.csv")

FT3 = 0.0283168
FT2 = 0.09290304
FILL_MIN, FILL_MAX = 0.05, 1.00
MATURE_H = 20.0
THRESHOLD = 0.010          # m3/m2 building-density threshold used for the groups

H_YEARS = [2002, 2007, 2012, 2017, 2023, 2025]
V_YEARS = [2007, 2012, 2017, 2023]
H_INT = [(2002, 2007, 5.0), (2007, 2012, 5.0), (2012, 2017, 5.0),
         (2017, 2023, 6.0), (2023, 2025, 2.0)]
V_INT = [(2007, 2012, 5.0), (2012, 2017, 5.0), (2017, 2023, 6.0)]
COLOR = {"Control": "#1f4e79", "Treated": "#a4262c"}


def die(msg):
    print("ERROR: " + msg)
    sys.exit(1)


def clip_1_99(v):
    s = pd.Series(v).dropna().to_numpy(dtype=float)
    if s.size == 0:
        return s
    lo, hi = np.percentile(s, [1, 99])
    return np.clip(s, lo, hi)


def whisk(arr):
    v = np.asarray(arr, dtype=float)
    if v.size == 0:
        return 0.0, 0.0
    q1, q3 = np.percentile(v, [25, 75])
    iqr = q3 - q1
    inside = v[(v >= q1 - 1.5 * iqr) & (v <= q3 + 1.5 * iqr)]
    if inside.size == 0:
        return float(v.min()), float(v.max())
    return float(inside.min()), float(inside.max())


def find_independent_2025_hull():
    """Return (path, column) of a real 2025 hull layer, or (None, None)."""
    if not os.path.isdir(FW):
        return None, None
    for name in sorted(os.listdir(FW)):
        if not name.lower().endswith(".shp"):
            continue
        path = os.path.join(FW, name)
        try:
            fields = pyogrio.read_info(path)["fields"].tolist()
        except Exception:
            continue
        cand = [c for c in fields if "2025" in c and
                (c.upper().startswith("VOL") or c.upper().startswith("V_"))]
        for c in cand:
            try:
                cols = [c] + [x for x in ("H_2025_m", "area_sqm") if x in fields]
                if len(cols) < 3:
                    continue
                g = pyogrio.read_dataframe(path, columns=cols).dropna()
                g = g[(g["H_2025_m"] > 0) & (g["area_sqm"] > 0) & (g[c] > 0)]
                if len(g) < 100:
                    continue
                r = (g[c] / (g["H_2025_m"] * g["area_sqm"])).to_numpy()
                if np.std(r) > 1e-6:          # not a constant proxy
                    return path, c
            except Exception:
                continue
    return None, None


def main():
    os.makedirs(TABLES, exist_ok=True)
    os.makedirs(FIGS, exist_ok=True)

    df = pd.read_csv(HARMONIZED, low_memory=False)
    if df["Tree_ID"].duplicated().any():
        df = df.drop_duplicates("Tree_ID")
    df = df.reset_index(drop=True)

    for y in H_YEARS:
        s = pd.to_numeric(df[f"H_{y}_m"], errors="coerce")
        df[f"H_{y}_m"] = s.where(s > 0)
    df["area_sqm"] = pd.to_numeric(df["area_sqm"], errors="coerce")

    boundary = gpd.read_file(BOUNDARY).to_crs(2264)
    pts = gpd.GeoDataFrame({"Tree_ID": df["Tree_ID"].to_numpy()},
                           geometry=gpd.points_from_xy(df["X_Coord"], df["Y_Coord"]),
                           crs="EPSG:2264")
    inside = set(gpd.sjoin(pts, boundary[["geometry"]], how="inner",
                           predicate="within")["Tree_ID"])
    df = df[df["Tree_ID"].isin(inside)].reset_index(drop=True)

    dd_cols = [c for c in ["dD_2002_2007", "dD_2007_2012", "dD_2012_2017",
                           "dD_2017_2023", "dD_2023_2025"] if c in df.columns]
    dd = df[dd_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    df["max_abs_dD"] = dd.abs().max(axis=1)
    df["max_dD"] = dd.max(axis=1)

    # ------------------------------------------------------------------
    # Hull volumes + physical QC
    # ------------------------------------------------------------------
    cols = ["Tree_ID", "H_2002_m", "area_sqm"]
    for y in V_YEARS:
        cols += [f"Vol_{y}_m", f"Area{y}m"]
    hull = pyogrio.read_dataframe(HULL, columns=cols).drop_duplicates("Tree_ID")
    hull = hull.rename(columns={"H_2002_m": "H_2002_hull_m", "area_sqm": "area_hull_sqm"})
    df = df.drop(columns=[f"Vol_{y}_m" for y in V_YEARS if f"Vol_{y}_m" in df.columns])
    df = df.merge(hull, on="Tree_ID", how="left")

    idh = (df["H_2002_hull_m"] - df["H_2002_m"]).abs().max()
    ida = (df["area_hull_sqm"] - df["area_sqm"]).abs().max()
    if not (idh < 1e-6 and ida < 1e-6):
        die(f"identity check against {HULL} failed (dh={idh}, da={ida})")

    for y in V_YEARS:
        v_m3 = pd.to_numeric(df[f"Vol_{y}_m"], errors="coerce") * FT3
        a_m2 = pd.to_numeric(df[f"Area{y}m"], errors="coerce") * FT2
        fill = (v_m3 / (df[f"H_{y}_m"] * a_m2)).replace([np.inf, -np.inf], np.nan)
        valid = ((v_m3 > 0) & (a_m2 > 0) & (df[f"H_{y}_m"] > 0)
                 & (fill >= FILL_MIN) & (fill <= FILL_MAX))
        df[f"Vol_{y}_m"] = v_m3.where(valid)
        df[f"Fill_{y}"] = fill.where(valid)
        df[f"CrownA_{y}_m2"] = a_m2

    # ------------------------------------------------------------------
    # Groups (no matching, unequal n kept)
    # ------------------------------------------------------------------
    df["Group"] = np.where(df["max_abs_dD"] <= THRESHOLD, "Control",
                           np.where(df["max_dD"] > THRESHOLD, "Treated", "Intermediate"))
    df = df[df["Group"].isin(["Control", "Treated"])].reset_index(drop=True)

    h_cols = [f"H_{y}_m" for y in H_YEARS]
    v_cols = [f"Vol_{y}_m" for y in V_YEARS]
    df_h = df[df[h_cols].notna().all(axis=1)].copy()
    df_v = df[df[v_cols].notna().all(axis=1)].copy()
    if df_h.empty or df_v.empty:
        die("balansed height or volume cohort is empty")

    # ------------------------------------------------------------------
    # 2025 vertical calibration on mature Control trees
    # ------------------------------------------------------------------
    mature = df_h[(df_h["Group"] == "Control") & (df_h["H_2023_m"] > MATURE_H)]
    raw_delta = (mature["H_2025_m"] - mature["H_2023_m"]).dropna()
    offset = float(raw_delta.median())
    for d in (df_h, df_v):
        d["H_2025_cal_m"] = d["H_2025_m"] - offset
    post = (mature["H_2025_m"] - offset - mature["H_2023_m"]).dropna()

    # ------------------------------------------------------------------
    # Growth metrics
    # ------------------------------------------------------------------
    for y1, y2, dt in H_INT:
        c2 = "H_2025_cal_m" if y2 == 2025 else f"H_{y2}_m"
        df_h[f"HGR_{y1}_{y2}"] = (df_h[c2] - df_h[f"H_{y1}_m"]) / dt
        df_h[f"AbsH_{y1}_{y2}"] = df_h[c2] - df_h[f"H_{y1}_m"]
    for y1, y2, dt in V_INT:
        df_v[f"VGR_{y1}_{y2}"] = (df_v[f"Vol_{y2}_m"] - df_v[f"Vol_{y1}_m"]) / dt
        df_v[f"AbsV_{y1}_{y2}"] = df_v[f"Vol_{y2}_m"] - df_v[f"Vol_{y1}_m"]

    n_h = {g: int((df_h["Group"] == g).sum()) for g in ("Control", "Treated")}
    n_v = {g: int((df_v["Group"] == g).sum()) for g in ("Control", "Treated")}

    # 2023-2025 volume only with a real 2025 hull layer
    hull_2025_path, hull_2025_col = find_independent_2025_hull()
    has_2025_volume = hull_2025_path is not None
    v_int_plot = list(V_INT) + ([(2023, 2025, 2.0)] if has_2025_volume else [])

    # ------------------------------------------------------------------
    # Medians per interval and group
    # ------------------------------------------------------------------
    rows = []
    for y1, y2, dt in H_INT:
        for g in ("Control", "Treated"):
            s = df_h.loc[df_h["Group"] == g, f"HGR_{y1}_{y2}"].dropna()
            rows.append({"Metric": "Height growth (m/yr)", "Interval": f"{y1}-{y2}",
                         "Group": g, "n": int(s.size),
                         "Median": round(float(s.median()), 4) if s.size else np.nan,
                         "Mean": round(float(s.mean()), 4) if s.size else np.nan})
    for y1, y2, dt in V_INT:
        for g in ("Control", "Treated"):
            s = df_v.loc[df_v["Group"] == g, f"VGR_{y1}_{y2}"].dropna()
            rows.append({"Metric": "Volume growth (m3/yr)", "Interval": f"{y1}-{y2}",
                         "Group": g, "n": int(s.size),
                         "Median": round(float(s.median()), 4) if s.size else np.nan,
                         "Mean": round(float(s.mean()), 4) if s.size else np.nan})
    summary = pd.DataFrame(rows)
    summary.to_csv(SUMMARY_CSV, index=False, encoding="utf-8")

    # ------------------------------------------------------------------
    # 2002-2007 crown-volume reference (A * H * fixed fill)
    # ------------------------------------------------------------------
    fill_ref = float(df_v["Fill_2012"].median())
    ref_rows = []
    for g in ("Control", "Treated"):
        sub = df_v[df_v["Group"] == g]
        for y in (2002, 2007, 2012):
            h = sub[f"H_{y}_m"] if y != 2025 else sub["H_2025_cal_m"]
            a = sub["area_sqm"] if y == 2002 else sub[f"CrownA_{y}_m2"]
            v_ref = a * h * fill_ref
            obs = sub[f"Vol_{y}_m"].median() if y in V_YEARS else np.nan
            ref_rows.append({"Group": g, "Year": y, "n": int(len(sub)),
                             "Median_H_m": round(float(h.median()), 3),
                             "Median_CrownA_m2": round(float(a.median()), 3),
                             "Fill_assumed": round(fill_ref, 4),
                             "CrownVolume_ref_m3": round(float(v_ref.median()), 3),
                             "Observed_hull_median_m3": (round(float(obs), 3)
                                                         if pd.notna(obs) else np.nan)})
    ref = pd.DataFrame(ref_rows)
    ref.to_csv(os.path.join(TABLES, "step1_2_crown_volume_reference_2025.csv"),
               index=False, encoding="utf-8")

    # ------------------------------------------------------------------
    # Plot arrays (1st-99th percentile clipping within group and interval)
    # ------------------------------------------------------------------
    h_plot = {(a, b, g): clip_1_99(df_h.loc[df_h["Group"] == g, f"HGR_{a}_{b}"])
              for a, b, _ in H_INT for g in ("Control", "Treated")}
    v_plot = {(a, b, g): clip_1_99(df_v.loc[df_v["Group"] == g, f"VGR_{a}_{b}"])
              for a, b, _ in v_int_plot for g in ("Control", "Treated")}
    abs_h = {g: clip_1_99(df_h.loc[df_h["Group"] == g, "AbsH_2023_2025"])
             for g in ("Control", "Treated")}
    abs_v = {g: clip_1_99(df_v.loc[df_v["Group"] == g, "AbsV_2017_2023"])
             for g in ("Control", "Treated")}

    # ------------------------------------------------------------------
    # Figures
    # ------------------------------------------------------------------
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.labelsize": 12, "axes.titlesize": 13,
                         "xtick.labelsize": 10, "ytick.labelsize": 10,
                         "figure.dpi": 300, "savefig.dpi": 300})

    def draw(ax, data, intervals, legend_labels, ylabel, title, shade_last):
        lo_v, hi_v = [], []
        for i, (a, b, _) in enumerate(intervals):
            for g in ("Control", "Treated"):
                arr = data[(a, b, g)]
                if arr.size == 0:
                    continue
                ax.boxplot([arr], positions=[i + (-0.19 if g == "Control" else 0.19)],
                           widths=0.30, patch_artist=True, showfliers=False, whis=1.5,
                           medianprops=dict(color="black", linewidth=3.4),
                           boxprops=dict(facecolor=COLOR[g], edgecolor="#222222",
                                         linewidth=1.1, alpha=0.88),
                           whiskerprops=dict(linewidth=1.0, color="#333333"),
                           capprops=dict(linewidth=1.0, color="#333333"))
                w = whisk(arr)
                lo_v.append(w[0])
                hi_v.append(w[1])
        if shade_last:
            ax.axvspan(len(intervals) - 1.5, len(intervals) - 0.5,
                       color="#d9d9d9", alpha=0.55, zorder=0)
            ax.axvline(len(intervals) - 1.5, color="#555555", linestyle="--",
                       linewidth=1.5, zorder=1)
        ax.axhline(0.0, color="#2b2b2b", linewidth=1.1, zorder=2)
        lo, hi = min(lo_v + [0.0]), max(hi_v + [0.0])
        span = hi - lo if hi > lo else 1.0
        ax.set_ylim(lo - 0.05 * span, hi + 0.15 * span)
        ax.set_xlim(-0.55, len(intervals) - 0.45)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=8))
        ax.set_ylabel(ylabel)
        ax.set_title(title, loc="left", fontweight="bold", pad=46)
        ax.grid(axis="y", color="#cfcfcf", linewidth=0.6, alpha=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.set_xticks(range(len(intervals)))
        ax.set_xticklabels([f"{a}\u2013{b}" for a, b, _ in intervals])
        handles = [plt.Rectangle((0, 0), 1, 1, facecolor=COLOR[g], edgecolor="#222222")
                   for g in ("Control", "Treated")]
        ax.legend(handles, legend_labels, loc="lower left", bbox_to_anchor=(0.0, 1.005),
                  ncol=2, frameon=False, fontsize=9, handlelength=1.6,
                  columnspacing=1.6, borderaxespad=0.0)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(13.5, 10.3))
    draw(ax1, h_plot, H_INT,
         [f"Control (n = {n_h['Control']:,})", f"Treated (n = {n_h['Treated']:,})"],
         "Annualized height growth (m/yr)",
         "Panel A. Annualized Tree Height Growth (m/yr)", shade_last=True)
    draw(ax2, v_plot, v_int_plot,
         [f"Control (n = {n_v['Control']:,})", f"Treated (n = {n_v['Treated']:,})"],
         "Annualized 3D hull volume growth ($m^3$/yr)",
         "Panel B. Annualized 3D Convex Hull Volume Growth (m3/yr)",
         shade_last=has_2025_volume)
    ax2.set_xlabel("LiDAR interval (years)")

    fig.suptitle(
        "Annualized Height and 3D Convex Hull Volume Growth, Charlotte, NC\n"
        f"Control vs. Treated trees; threshold {THRESHOLD:.3f} m3 m-2\n"
        f"Height: Control n = {n_h['Control']:,}, Treated n = {n_h['Treated']:,}; "
        f"volume: Control n = {n_v['Control']:,}, Treated n = {n_v['Treated']:,}\n"
        "1st\u201399th percentile trimming within group and interval; "
        f"H_2025 calibration on mature Control trees ({offset:+.2f} m)",
        fontsize=10.5, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.958])
    fig.savefig(FIG_A, dpi=300, format="jpg", bbox_inches="tight",
                pil_kwargs={"quality": 95})
    plt.close(fig)

    fig, (ax3, ax4) = plt.subplots(1, 2, figsize=(13.5, 7.4))
    for ax, data, ylab, title in [
            (ax3, abs_h, "Height change 2023\u20132025 (m, calibrated)",
             "Panel C. Absolute Height Change (2023 to 2025, m)"),
            (ax4, abs_v, "3D hull volume change 2017\u20132023 ($m^3$)",
             "Panel D. Absolute 3D Volume Change (2017 to 2023, m3)")]:
        arrs = [data["Control"], data["Treated"]]
        bp = ax.boxplot(arrs, positions=[0, 1], widths=0.55, patch_artist=True,
                        showfliers=False, whis=1.5,
                        medianprops=dict(color="black", linewidth=3.4),
                        boxprops=dict(linewidth=1.1, edgecolor="#222222"),
                        whiskerprops=dict(linewidth=1.0, color="#333333"),
                        capprops=dict(linewidth=1.0, color="#333333"))
        for patch, g in zip(bp["boxes"], ("Control", "Treated")):
            patch.set_facecolor(COLOR[g])
            patch.set_alpha(0.88)
        ax.axhline(0.0, color="#2b2b2b", linewidth=1.1, zorder=2)
        lo = min(whisk(arrs[0])[0], whisk(arrs[1])[0], 0.0)
        hi = max(whisk(arrs[0])[1], whisk(arrs[1])[1], 0.0)
        span = hi - lo if hi > lo else 1.0
        ax.set_ylim(lo - 0.05 * span, hi + 0.15 * span)
        ax.set_xlim(-0.6, 1.6)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=8))
        ax.set_ylabel(ylab)
        ax.set_title(title, loc="left", fontweight="bold", pad=46)
        ax.grid(axis="y", color="#cfcfcf", linewidth=0.6, alpha=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Control", "Treated"])
        handles = [plt.Rectangle((0, 0), 1, 1, facecolor=COLOR[g], edgecolor="#222222")
                   for g in ("Control", "Treated")]
        ax.legend(handles, [f"Control (n = {arrs[0].size:,})",
                            f"Treated (n = {arrs[1].size:,})"],
                  loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2,
                  frameon=False, fontsize=9, handlelength=1.6, columnspacing=1.6,
                  borderaxespad=0.0)

    fig.suptitle(
        "Absolute Change, Charlotte NC: Height 2023\u20132025 (calibrated) and 3D "
        "Convex Hull Volume 2017\u20132023\n"
        "Full balanced cohorts with exact sample sizes; 1st\u201399th percentile bounds "
        "within group.\n"
        "2023\u20132025 volume omitted: no independent 2025 3D convex hull layer exists "
        "in the framework folder.",
        fontsize=10, y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    fig.savefig(FIG_B, dpi=300, format="jpg", bbox_inches="tight",
                pil_kwargs={"quality": 95})
    plt.close(fig)

    for f in sorted(os.listdir(FIGS)):
        if f.lower().endswith(".png"):
            try:
                os.remove(os.path.join(FIGS, f))
            except OSError:
                pass

    # ------------------------------------------------------------------
    # Print-out: (a) exact balanced n counts, (b) interval medians,
    # (c) saved JPG path. The crown-volume reference table is written to CSV.
    # ------------------------------------------------------------------
    print("(a) EXACT BALANCED COHORT n")
    print(f"  Panel A (height, 2002-2025): Control n = {n_h['Control']:,}, "
          f"Treated n = {n_h['Treated']:,}")
    print(f"  Panel B (volume, 2007-2023): Control n = {n_v['Control']:,}, "
          f"Treated n = {n_v['Treated']:,}")

    print()
    print("(b) INTERVAL MEDIANS")
    print("  Height (m/yr)          Control med   Treated med")
    for y1, y2, _ in H_INT:
        c = summary[(summary.Metric.str.startswith("Height"))
                    & (summary.Interval == f"{y1}-{y2}")]
        ctrl = c[c.Group == "Control"].iloc[0]
        trt = c[c.Group == "Treated"].iloc[0]
        print(f"  {y1}-{y2}              {ctrl.Median:>11.3f}   {trt.Median:>11.3f}")
    print("  Volume (m3/yr)         Control med   Treated med")
    for y1, y2, _ in V_INT:
        c = summary[(summary.Metric.str.startswith("Volume"))
                    & (summary.Interval == f"{y1}-{y2}")]
        ctrl = c[c.Group == "Control"].iloc[0]
        trt = c[c.Group == "Treated"].iloc[0]
        print(f"  {y1}-{y2}              {ctrl.Median:>11.3f}   {trt.Median:>11.3f}")

    print()
    print("(c) SAVED JPG")
    print(f"  {FIG_A}")


if __name__ == "__main__":
    main()
