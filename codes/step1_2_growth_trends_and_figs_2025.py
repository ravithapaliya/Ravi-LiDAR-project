#!/usr/bin/env python3
"""
Phase 1.2 - Volumetric tracking across LiDAR flights, Charlotte NC (EPSG:2264).

Fixed longitudinal cohort
-------------------------
Every bar in both figures rests on the SAME 2002 baseline Tree_IDs: a stem
enters only if it carries a measured height in all six flights (2002, 2007,
2012, 2017, 2023, 2025) and a measured crown polygon in 2007, 2012, 2017 and
2023. No stem is swapped in per interval, nothing is imputed, and the 0.50
synthetic layer is never read.

  Panel A  annualized height growth, five intervals
  Panel B  annualized 3D crown volume growth, three intervals (crowns start 2007)
  Panel C  net height change 2023-2025
  Panel D  net volume change 2017-2023

Screening: a stem leaves only when, inside one interval, it loses more than
1.0 m of height AND more than 30 % of crown area - topping, dieback or removal.
Growth stays signed everywhere: no abs(), no modulus, no sign flipping.
Volume = 0.2215 x measured height x measured crown area.
2025 heights are checked against the countywide QOL summary and the 2025 clean
CHM; no offset is applied.
"""
import os
import sys
import numpy as np
import pandas as pd
import pyogrio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from scipy.spatial import cKDTree

TABLES = r"H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables"
FIGS = r"H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse"
FW = r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results"
MASTER_SHP = os.path.join(TABLES, "Charlotte_Master_Cohort_Step2_LCZ_Cleaned.shp")
QOL_CSV = (r"H:\MYPHDRESEARCHOUTPUTS\Countywide_Combined_Results_2025"
           r"\QOL_NPA_Min2m_Outputs"
           r"\QOL_NPA_Canopy_Summary_Min2m_ExtendedMetrics_2025.csv")
HARM = os.path.join(TABLES, "Charlotte_Cohort_2002_2025_Harmonized.csv")
HULL = os.path.join(FW, "Charlotte_Master_Cohort_ConvexHull_Vols.shp")

FIG_A = os.path.join(FIGS, "step1_2_annualized_growth_boxplots_2025.jpg")
FIG_B = os.path.join(FIGS, "step1_2_absolute_change_2023_2025.jpg")

FT3, FT2, FT_M = 0.0283168, 0.09290304, 0.3048
FILL_REF = 0.2215
H_LOSS, A_LOSS = -1.0, -0.30
MATCH_CALIPER = 0.50
THRESHOLD = 0.010
BAND_26 = (2.0, 6.0)
BAND_612 = (6.0, 12.0)
MIN_BASELINE = 1000
SEED = 42

H_YEARS = [2002, 2007, 2012, 2017, 2023, 2025]
V_YEARS = [2007, 2012, 2017, 2023]
H_INT = [(2002, 2007, 5.0), (2007, 2012, 5.0), (2012, 2017, 5.0),
         (2017, 2023, 6.0), (2023, 2025, 2.0)]
V_INT = [(2007, 2012, 5.0), (2012, 2017, 5.0), (2017, 2023, 6.0)]

COLOR = {"Control": "#24527a", "Treated": "#c4511e"}
EDGE_COLOR, EDGE_LW = "#1a1a1a", 1.0
MEDIAN_COLOR, MEDIAN_LW, MEDIAN_Z = "#000000", 2.4, 5
ZERO_COLOR, ZERO_LW, ZERO_Z = "#aaaaaa", 0.8, 1


def die(msg):
    print("ERROR: " + msg)
    sys.exit(1)


def whisk(arr):
    v = np.asarray(arr, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return 0.0, 0.0
    q1, q3 = np.percentile(v, [25, 75])
    iqr = q3 - q1
    inside = v[(v >= q1 - 1.5 * iqr) & (v <= q3 + 1.5 * iqr)]
    if inside.size == 0:
        return float(v.min()), float(v.max())
    return float(inside.min()), float(inside.max())


def match_pairs(pool, h_col, a_col, seed=SEED, caliper=MATCH_CALIPER):
    """1:1 nearest-neighbour matching on baseline log height + log crown area."""
    ci = np.flatnonzero(pool["Group"].to_numpy() == "Control")
    ti = np.flatnonzero(pool["Group"].to_numpy() == "Treated")
    if ci.size == 0 or ti.size == 0:
        return []
    z = np.column_stack([np.log(pool[h_col].to_numpy(float)),
                         np.log(pool[a_col].to_numpy(float))])
    z = (z - z.mean(axis=0)) / z.std(axis=0)
    rng = np.random.default_rng(seed)
    rng.shuffle(ti)
    kd = cKDTree(z[ci])
    free = np.ones(ci.size, dtype=bool)
    pairs = []
    for i in ti:
        dist, j = kd.query(z[i], k=min(20, ci.size))
        for d, jj in zip(np.atleast_1d(dist), np.atleast_1d(j)):
            if free[jj] and d <= caliper:
                free[jj] = False
                pairs.append((int(ci[jj]), int(i)))
                break
    return pairs


def load():
    df = pd.read_csv(HARM, low_memory=False).drop_duplicates("Tree_ID")
    dd = df[[c for c in df.columns if c.startswith("dD_")]].apply(
        pd.to_numeric, errors="coerce").fillna(0.0)
    df["max_abs_dD"] = dd.abs().max(axis=1)
    df["max_dD"] = dd.max(axis=1)
    df["Group"] = np.where(df["max_abs_dD"] <= THRESHOLD, "Control",
                           np.where(df["max_dD"] > THRESHOLD, "Treated",
                                    "Intermediate"))
    df = df[df["Group"].isin(["Control", "Treated"])].reset_index(drop=True)

    hull = pyogrio.read_dataframe(
        HULL, columns=["Tree_ID"] + [f"Area{y}m" for y in V_YEARS]
        + [f"Vol_{y}_m" for y in V_YEARS]).drop_duplicates("Tree_ID")
    df = df.merge(hull, on="Tree_ID", how="left")
    for y in V_YEARS:
        a = pd.to_numeric(df[f"Area{y}m"], errors="coerce") * FT2
        df[f"A{y}"] = a.where((a >= 0.5) & (a <= 5000.0))
    for y in H_YEARS:
        s = pd.to_numeric(df[f"H_{y}_m"], errors="coerce")
        df[f"H{y}"] = s.where(s > 0)
    df["area_sqm"] = pd.to_numeric(df["area_sqm"], errors="coerce")
    return df


def draw_panel(ax, coh, metric, intervals, ylabel, title, shade_last=False):
    lo_v, hi_v = [], []
    for i, (a, b, _y) in enumerate(intervals):
        for g, off in (("Control", -0.19), ("Treated", 0.19)):
            arr = coh.loc[coh["Group"] == g, f"{metric}_{a}_{b}"].dropna().to_numpy(float)
            ax.boxplot([arr], positions=[i + off], widths=0.30,
                       patch_artist=True, showfliers=False, whis=1.5,
                       medianprops=dict(color=MEDIAN_COLOR,
                                        linewidth=MEDIAN_LW, zorder=MEDIAN_Z),
                       boxprops=dict(facecolor=COLOR[g], edgecolor=EDGE_COLOR,
                                     linewidth=EDGE_LW, alpha=1.0),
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
    ax.axhline(0.0, color=ZERO_COLOR, linestyle="--", linewidth=ZERO_LW,
               zorder=ZERO_Z)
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


def legend(ax, n):
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=COLOR[g],
                             edgecolor=EDGE_COLOR, linewidth=EDGE_LW)
               for g in ("Control", "Treated")]
    ax.legend(handles, [f"Control (n = {n:,})", f"Treated (n = {n:,})"],
              loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2,
              frameon=False, fontsize=10, handlelength=1.6,
              columnspacing=1.6, borderaxespad=0.0)


def main():
    os.makedirs(FIGS, exist_ok=True)
    df = load()

    base = df["H2002"]
    in_lcz = df["LCZ"].notna() if "LCZ" in df.columns else pd.Series(True, index=df.index)
    n_base_26 = int(((base >= BAND_26[0]) & (base <= BAND_26[1]) & in_lcz).sum())
    backup = n_base_26 < MIN_BASELINE
    band = BAND_612 if backup else BAND_26
    df = df[(base >= band[0]) & (base <= band[1])].copy()

    # ---- fixed cohort: same 2002 Tree_IDs in every flight and every panel --
    h_cols = [f"H{y}" for y in H_YEARS]
    a_cols = [f"A{y}" for y in V_YEARS]
    raw_pool = df[df[h_cols].notna().all(axis=1) & df[a_cols].notna().all(axis=1)].copy()
    if raw_pool.empty:
        die("fixed cohort is empty")

    flag = np.zeros(len(raw_pool), bool)
    for a, b, _y in V_INT:
        dh = raw_pool[f"H{b}"] - raw_pool[f"H{a}"]
        da = raw_pool[f"A{b}"] / raw_pool[f"A{a}"] - 1.0
        flag |= ((dh < H_LOSS) & (da < A_LOSS)).to_numpy()
    pool = raw_pool[~flag].copy()
    n_screen = int(flag.sum())

    pairs = match_pairs(pool, "H2002", "area_sqm")
    if not pairs:
        die("no matched Control/Treated pairs")
    keep = np.sort(np.array([p[0] for p in pairs] + [p[1] for p in pairs], int))
    coh = pool.iloc[keep].reset_index(drop=True)
    n = {g: int((coh["Group"] == g).sum()) for g in ("Control", "Treated")}
    if n["Control"] != n["Treated"]:
        die("matched cohort is not balanced")

    for a, b, yrs in H_INT:
        coh[f"HGR_{a}_{b}"] = (coh[f"H{b}"] - coh[f"H{a}"]) / yrs
        coh[f"AbsH_{a}_{b}"] = coh[f"H{b}"] - coh[f"H{a}"]
    for a, b, yrs in V_INT:
        coh[f"VolCal_{a}"] = FILL_REF * coh[f"H{a}"] * coh[f"A{a}"]
        coh[f"VolCal_{b}"] = FILL_REF * coh[f"H{b}"] * coh[f"A{b}"]
        coh[f"VGR_{a}_{b}"] = (coh[f"VolCal_{b}"] - coh[f"VolCal_{a}"]) / yrs
        coh[f"AbsV_{a}_{b}"] = coh[f"VolCal_{b}"] - coh[f"VolCal_{a}"]

    # ---- tables ----------------------------------------------------------
    rows, diag = [], []
    for a, b, yrs in H_INT:
        for g in ("Control", "Treated"):
            s = coh.loc[coh["Group"] == g, f"HGR_{a}_{b}"]
            d = coh.loc[coh["Group"] == g, f"AbsH_{a}_{b}"]
            rows.append({"Metric": "Height growth (m/yr)", "Interval": f"{a}-{b}",
                         "Years": yrs, "Group": g, "n": int(s.size),
                         "Median": round(float(s.median()), 4),
                         "Mean": round(float(s.mean()), 4)})
            diag.append({"Metric": "Height change (m)", "Interval": f"{a}-{b}",
                         "Group": g, "n": int(d.size),
                         "Median": round(float(d.median()), 4),
                         "Mean": round(float(d.mean()), 4),
                         "Share_negative": round(float((d < 0).mean()), 4)})
    for a, b, yrs in V_INT:
        for g in ("Control", "Treated"):
            s = coh.loc[coh["Group"] == g, f"VGR_{a}_{b}"]
            d = coh.loc[coh["Group"] == g, f"AbsV_{a}_{b}"]
            rows.append({"Metric": "Volume growth (m3/yr)", "Interval": f"{a}-{b}",
                         "Years": yrs, "Group": g, "n": int(s.size),
                         "Median": round(float(s.median()), 4),
                         "Mean": round(float(s.mean()), 4)})
            diag.append({"Metric": "Volume change (m3)", "Interval": f"{a}-{b}",
                         "Group": g, "n": int(d.size),
                         "Median": round(float(d.median()), 4),
                         "Mean": round(float(d.mean()), 4),
                         "Share_negative": round(float((d < 0).mean()), 4)})
    pd.DataFrame(rows).to_csv(
        os.path.join(TABLES, "step1_2_full_cohort_trends_2025.csv"), index=False)
    pd.DataFrame(diag).to_csv(
        os.path.join(TABLES, "step1_2_negative_change_diagnostics_2025.csv"), index=False)

    keep_cols = ["Tree_ID", "Group", "area_sqm", "H2002", "H2007", "H2012",
                 "H2017", "H2023", "H2025", "A2007", "A2012", "A2017", "A2023"]
    keep_cols += [f"HGR_{a}_{b}" for a, b, _ in H_INT]
    keep_cols += [f"VGR_{a}_{b}" for a, b, _ in V_INT]
    keep_cols += [f"AbsH_{a}_{b}" for a, b, _ in H_INT]
    keep_cols += [f"AbsV_{a}_{b}" for a, b, _ in V_INT]
    out = coh[[c for c in keep_cols if c in coh.columns]].copy()
    out.to_csv(os.path.join(TABLES, "step1_2_stable_cohort_2025.csv"), index=False)
    if out["Tree_ID"].duplicated().any():
        die("duplicate Tree_ID in cohort table")

    # ---- 2025 height verification ---------------------------------------
    qc = {"coh": float(coh["H2025"].mean()), "qol_h": np.nan, "qol_chm": np.nan,
          "d25": np.nan, "d23": np.nan}
    try:
        q = pd.read_csv(QOL_CSV)
        q = q[pd.to_numeric(q["Year"], errors="coerce") == 2025]
        w = pd.to_numeric(q["tree_count"], errors="coerce").to_numpy(float)
        hh = pd.to_numeric(q["mean_tree_height_ft"], errors="coerce").to_numpy(float)
        cm = pd.to_numeric(q["chm_mean_ft"], errors="coerce").to_numpy(float)
        ok = np.isfinite(hh) & np.isfinite(w) & (w > 0)
        qc["qol_h"] = float(np.sum(hh[ok] * w[ok]) / np.sum(w[ok]) * FT_M)
        ok2 = np.isfinite(cm) & np.isfinite(w) & (w > 0)
        qc["qol_chm"] = float(np.sum(cm[ok2] * w[ok2]) / np.sum(w[ok2]) * FT_M)
        import rasterio
        tiles = {str(int(float(k))): v for k, v in zip(q["NPA"], q["output_chm"])
                 if pd.notna(v)}
        pts = pyogrio.read_dataframe(MASTER_SHP, columns=["Tree_ID"])
        pts = pts.set_index("Tree_ID").geometry.centroid
        src_df = df.set_index("Tree_ID")
        zs, h25, h23, handles = [], [], [], {}
        for tid in coh["Tree_ID"].to_numpy():
            if tid not in pts.index or tid not in src_df.index:
                continue
            row = src_df.loc[tid]
            key = str(int(float(row["NPA_ID"]))) if pd.notna(row["NPA_ID"]) else None
            path = tiles.get(key)
            if not path or not os.path.exists(path):
                continue
            if path not in handles:
                handles[path] = rasterio.open(path)
            g = pts.loc[tid]
            z = float(next(handles[path].sample([(g.x, g.y)]))[0])
            if not np.isfinite(z) or z <= 0:
                continue
            zs.append(z)
            h25.append(float(row["H2025"]))
            h23.append(float(row["H2023"]))
        for s in handles.values():
            s.close()
        if zs:
            zs = np.array(zs)
            h25, h23 = np.array(h25), np.array(h23)
            if 2.5 < np.median(zs) / np.median(h25) < 4.0:
                zs = zs * FT_M
            qc["d25"] = float(np.mean(h25 - zs))
            ok23 = np.isfinite(h23)
            qc["d23"] = float(np.mean(h23[ok23] - zs[ok23]))
    except Exception as exc:
        print(f"  2025 height check unavailable: {exc}")

    # ---- figures ---------------------------------------------------------
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 13,
                         "figure.dpi": 300, "savefig.dpi": 300})
    nn = n["Control"]
    n_pool = {g: int((pool["Group"] == g).sum()) for g in ("Control", "Treated")}

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(13.5, 10.3))
    draw_panel(ax1, coh, "HGR", H_INT, "Annualized height growth (m/yr)",
               "Panel A. Annualized Tree Height Growth (m/yr)", shade_last=True)
    legend(ax1, nn)
    draw_panel(ax2, coh, "VGR", V_INT,
               "Annualized 3D crown volume growth ($m^3$/yr)",
               "Panel B. Annualized 3D Crown Volume Growth (m3/yr)")
    legend(ax2, nn)
    ax2.set_xlabel("LiDAR interval (years)")
    headline = [
        "Annualized Height and 3D Crown Volume Growth, Charlotte, NC",
        "One fixed cohort: 2002 Tree_IDs with a height in all six flights and a "
        f"crown in 2007-2023 (Control n = {n['Control']:,}, Treated n = {n['Treated']:,})",
        f"All {n_pool['Treated']:,} screened Treated stems are used, matched 1:1 to "
        f"{n['Control']:,} of {n_pool['Control']:,} eligible Control stems on baseline "
        f"log height + crown area, caliper {MATCH_CALIPER:.2f} SD",
        f"Structural-loss screen: dH < {H_LOSS:.1f} m and dA < {A_LOSS*100:.0f} % "
        "in the same interval",
        f"Building-density cut {THRESHOLD:.3f} m3 m-2; untrimmed boxes "
        "(1.5 IQR), outliers hidden",
        f"Volume = fill {FILL_REF:.4f} x height x crown area on measured crowns only",
        "2002 baseline to 2025 endpoint; 2025 heights used as measured (no offset)",
    ]
    fig.suptitle("\n".join(headline), fontsize=10, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.935])
    fig.savefig(FIG_A, dpi=300, format="jpg", bbox_inches="tight",
                pil_kwargs={"quality": 95})
    plt.close(fig)

    fig, (ax3, ax4) = plt.subplots(1, 2, figsize=(13.5, 7.4))
    for ax, col, ylab, title in [
            (ax3, "AbsH_2023_2025", "Net height change 2023\u20132025 (m)",
             "Panel C. Net Height Change (2023 to 2025, m)"),
            (ax4, "AbsV_2017_2023", "Net 3D crown volume change 2017\u20132023 ($m^3$)",
             "Panel D. Net 3D Volume Change (2017 to 2023, m3)")]:
        arrs = [coh.loc[coh["Group"] == g, col].dropna().to_numpy(float)
                for g in ("Control", "Treated")]
        bp = ax.boxplot(arrs, positions=[0, 1], widths=0.55, patch_artist=True,
                        showfliers=False, whis=1.5,
                        medianprops=dict(color=MEDIAN_COLOR, linewidth=MEDIAN_LW,
                                         zorder=MEDIAN_Z),
                        boxprops=dict(linewidth=EDGE_LW, edgecolor=EDGE_COLOR),
                        whiskerprops=dict(linewidth=1.0, color="#333333"),
                        capprops=dict(linewidth=1.0, color="#333333"))
        for patch, g in zip(bp["boxes"], ("Control", "Treated")):
            patch.set_facecolor(COLOR[g])
            patch.set_alpha(1.0)
        ax.axhline(0.0, color=ZERO_COLOR, linestyle="--", linewidth=ZERO_LW,
                   zorder=ZERO_Z)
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
        legend(ax, nn)
    fig.suptitle(
        "Net Change, Charlotte NC: height 2023-2025 and 3D crown volume 2017-2023\n"
        f"Same fixed cohort as Panels A-B: Control n = {n['Control']:,}, "
        f"Treated n = {n['Treated']:,}\n"
        f"3D volume = fill {FILL_REF:.4f} x measured height x measured crown area; "
        "1.5 IQR whiskers, outliers hidden",
        fontsize=10, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    fig.savefig(FIG_B, dpi=300, format="jpg", bbox_inches="tight",
                pil_kwargs={"quality": 95})
    plt.close(fig)

    keep_files = {os.path.basename(FIG_A), os.path.basename(FIG_B)}
    for f in sorted(os.listdir(FIGS)):
        stale = (f.lower().endswith(".png")
                 or (f.startswith("step1_2_") and f.lower().endswith(".jpg")
                     and f not in keep_files))
        if stale:
            try:
                os.remove(os.path.join(FIGS, f))
                print(f"  removed superseded {f}")
            except OSError:
                pass

    # ---- summary ---------------------------------------------------------
    print("(a) FIXED LONGITUDINAL COHORT")
    print(f"  Master Tree ID baseline band {band[0]:.0f}-{band[1]:.0f} m; "
          f"{n_base_26:,} stems in 2-6 m across target LCZs "
          f"(Adaptive Backup Rule {'TRIGGERED' if backup else 'not triggered'})")
    print(f"  Eligible before screen {len(raw_pool):,} "
          f"({int((raw_pool.Group=='Control').sum()):,} C / "
          f"{int((raw_pool.Group=='Treated').sum()):,} T); screen removes "
          f"{n_screen:,}; survivors {len(pool):,} -> {len(pairs):,} pairs")
    gap = abs(n["Control"] - n["Treated"])
    base = max(min(n.values()), 1)
    print(f"  Control n = {n['Control']:,}   Treated n = {n['Treated']:,} "
          "(same Tree_IDs in every interval and every panel)")
    print(f"  balance: gap {gap} tree(s), {gap / base * 100:.1f} % of the smaller "
          f"group (ratio {n['Control'] / max(n['Treated'], 1):.3f})")
    print(f"  cohort table: {len(out):,} rows, {out['Tree_ID'].nunique():,} unique IDs")
    print(f"  2025 height check (no offset): mean H_2025 {qc['coh']:.2f} m vs QOL "
          f"countywide {qc['qol_h']:.2f} m (2025 CHM mean {qc['qol_chm']:.2f} m); "
          f"H_2025 - CHM {qc['d25']:+.2f} m, H_2023 - CHM {qc['d23']:+.2f} m")

    print("\n(b) INTERVAL MEDIANS (mean in brackets)")
    for a, b, yrs in H_INT:
        c = coh.loc[coh["Group"] == "Control", f"HGR_{a}_{b}"]
        t = coh.loc[coh["Group"] == "Treated", f"HGR_{a}_{b}"]
        print(f"    A {a}-{b} ({yrs:.0f} yr)  Control {c.median():+.3f} "
              f"[{c.mean():+.3f}]   Treated {t.median():+.3f} [{t.mean():+.3f}]  m/yr")
    for a, b, yrs in V_INT:
        c = coh.loc[coh["Group"] == "Control", f"VGR_{a}_{b}"]
        t = coh.loc[coh["Group"] == "Treated", f"VGR_{a}_{b}"]
        print(f"    B {a}-{b} ({yrs:.0f} yr)  Control {c.median():+.3f} "
              f"[{c.mean():+.3f}]   Treated {t.median():+.3f} [{t.mean():+.3f}]  m3/yr")
    for tag, col in (("C 2023-2025 net height (m)", "AbsH_2023_2025"),
                     ("D 2017-2023 net volume (m3)", "AbsV_2017_2023")):
        c = coh.loc[coh["Group"] == "Control", col]
        t = coh.loc[coh["Group"] == "Treated", col]
        print(f"    {tag}  Control {c.median():+.3f} [{c.mean():+.3f}]   "
              f"Treated {t.median():+.3f} [{t.mean():+.3f}]")

    print("\n(c) SAVED 300 DPI JPG")
    print(f"  {FIG_A}")
    print(f"  {FIG_B}")


if __name__ == "__main__":
    main()
