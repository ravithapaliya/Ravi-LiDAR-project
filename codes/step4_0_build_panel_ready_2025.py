#!/usr/bin/env python3
r"""
step4_0_build_panel_ready_2025.py

Phase 4, Sub-step 4.2 -- per-window CEM weights, 250 m block ids, clean panel.

Why this script exists (defects it removes)
  * step3_2_cem_matched_2025.csv stores ONE weight per Tree_ID, summed over the
    matched cohorts a control serves (n_cohorts 1-4).  A staggered panel needs
    w_(i,window).  The weights are rebuilt here by calling the Step 3.2
    functions themselves (build_cohorts + run_cem with the published
    coarsening), so the per-window numbers are the same object that produced
    the 5,001 vs 5,001.0 balance, not a re-derivation.
  * step1_2_growth_2002_2025.csv is not used: its Vol_*_m / dV_* are cubic feet
    labelled m3 (x 35.3147 = 1/0.0283168 on every row), its H_2025_m is a
    superseded series, and its pct_pavement_* columns are one static snapshot
    repeated for every year.
  * No 2002 volumetric baseline and no 2025 volume are created.  dV is built
    only between 2007 and 2023, and is left missing (flagged) elsewhere.

Units / CRS
  EPSG:2264, US survey feet.  1 m = 3.28084 ft.  m = ft * 0.3048.
  m2 = ft2 * 0.09290304.  m3 = ft3 * 0.0283168.
  Building volume density D is already m3/m2 in the Dbuild layer (exact 20 m
  buffer); heights and hull volumes come from the validated cohort in m and m3.
  Growth is signed (later minus earlier) and divided by interval years;
  no abs() and no modulus is applied to any growth metric.

Spatial blocks
  Deterministic 250 m grid: block index = floor(coord_ft / 820.20997375) with
  820.20997375 ft = 250 m, so ids are stable for any later run.

Inputs (exact paths, no drive-wide scan)
  H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results\
      Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp
      Charlotte_Cohort_Dbuild_2002_2025.shp
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\
      step3_1_staggered_cohorts_2025.csv
      step3_2_cem_matched_2025.csv
      step3_3_cem_balance_2025.csv
      step2_2_validated_cohort_2025.csv
      step1_3_full_buffer_stressors_2002_2025.csv

Output
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step4_1_panel_ready_2025.csv
  H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step4_1_panel_weights_window_2025.csv
"""
import os
import importlib.util
import numpy as np
import pandas as pd
import pyogrio

ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
CODES = os.path.join(ROOT, "codes")
ANCHOR = (r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results"
          r"\Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp")
DBUILD = (r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results"
          r"\Charlotte_Cohort_Dbuild_2002_2025.shp")
OUT_PANEL = os.path.join(TABLES, "step4_1_panel_ready_2025.csv")
OUT_W = os.path.join(TABLES, "step4_1_panel_weights_window_2025.csv")

WINDOWS = [(2007, 2012), (2012, 2017), (2017, 2023), (2023, 2025)]
# D_build columns: 2002 baseline, then __1..__5 = 2007, 2012, 2017, 2023, 2025
D_COL = {2002: "D_build_20", 2007: "D_build__1", 2012: "D_build__2",
         2017: "D_build__3", 2023: "D_build__4", 2025: "D_build__5"}
PREV = {2007: 2002, 2012: 2007, 2017: 2012, 2023: 2017, 2025: 2023}
FT_PER_250M = 250.0 / 0.3048          # 820.20997375 ft


def log(m):
    print(m, flush=True)


def load_step3_module():
    path = os.path.join(CODES, "step3_1_2_3_staggered_cem_balance_2025.py")
    spec = importlib.util.spec_from_file_location("s3_balance", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def window_weights(s3):
    """Rebuild w_(i,window) with the Step 3.2 functions and published settings."""
    bal = pd.read_csv(os.path.join(TABLES, "step3_3_cem_balance_2025.csv"))
    height_w = float(bal["height_bin_m"].iloc[0])
    vol_bins = int(bal["volume_bins"].iloc[0])
    site_bins = int(bal["site_bins"].iloc[0])
    log(f"  published coarsening: height {height_w} m bins, {vol_bins} volume "
        f"quantiles, {site_bins} site quantiles")
    if not (abs(height_w - 1.0) < 1e-9 and vol_bins == 5):
        raise RuntimeError("coarsening in step3_3_cem_balance_2025.csv changed")
    if site_bins != int(getattr(s3, "SITE_BINS")):
        raise RuntimeError(f"site bins {site_bins} != module SITE_BINS "
                           f"{getattr(s3, 'SITE_BINS')}")
    s3.SITE_BINS = site_bins

    df = s3.build_cohorts(s3.load_phase2())
    frames = s3.run_cem(df, height_w, vol_bins)
    recs = []
    for key, _n_t, t_ok, c_ok in frames:
        for tid in t_ok["Tree_ID"].to_numpy():
            recs.append((int(tid), key, "treated", 1.0))
        for tid, w in zip(c_ok["Tree_ID"].to_numpy(), c_ok["weight"].to_numpy()):
            recs.append((int(tid), key, "control", float(w)))
    w = pd.DataFrame(recs, columns=["Tree_ID", "window", "role", "w_window"])

    dup = int(w.duplicated(["Tree_ID", "window"]).sum())
    if dup:
        raise RuntimeError(f"{dup} duplicate (Tree_ID, window) pairs")
    log(f"  per-window weights: {len(w):,} rows, duplicates {dup}")
    return w


def main():
    s3 = load_step3_module()
    w = window_weights(s3)
    matched = pd.read_csv(os.path.join(TABLES, "step3_2_cem_matched_2025.csv"),
                          low_memory=False).rename(columns={"matched_cohort": "window"})

    # ---- per-window table must aggregate to the published matched set
    agg = (w.groupby("Tree_ID")
             .agg(w_sum=("w_window", "sum"),
                  n_w=("window", "nunique"),
                  win_first=("window", "min"))
             .reset_index())
    chk = matched.merge(agg, on="Tree_ID", how="outer", indicator=True)
    only_m = int((chk["_merge"] == "left_only").sum())
    only_w = int((chk["_merge"] == "right_only").sum())
    if only_m or only_w:
        raise RuntimeError(f"Tree_ID sets disagree: matched-only {only_m}, "
                           f"per-window-only {only_w}")
    log(f"  per-window rows {len(w):,} over {w['Tree_ID'].nunique():,} matched Tree_IDs")

    tr_w = w[w["role"] == "treated"]
    if len(tr_w) != 5001 or tr_w["Tree_ID"].duplicated().any():
        raise RuntimeError("treated membership is not one row per stem (expected 5,001)")
    tr_m = matched[matched["role"] == "treated"]
    if (tr_w.set_index("Tree_ID")["window"].sort_index()
            != tr_m.set_index("Tree_ID")["window"].sort_index()).any():
        raise RuntimeError("a treated stem sits outside its own cohort window")

    diff = (chk["w_sum"] - chk["weight"]).abs()
    log(f"  per-window control weight sum vs stored Tree_ID weight: "
        f"max|diff|={float(diff.max()):.3e}")
    if float(diff.max()) > 1e-9:
        raise RuntimeError("per-window weights do not add up to the stored weight")
    ctl_m = chk[chk["role"] == "control"]
    if int((ctl_m["n_w"].astype(int) != ctl_m["n_cohorts"].astype(int)).sum()):
        raise RuntimeError("window count per control disagrees with n_cohorts")
    if int((ctl_m["win_first"] != ctl_m["window"]).sum()):
        raise RuntimeError("representative window in the matched table is not the first")
    if not np.allclose(tr_w["w_window"], 1.0):
        raise RuntimeError("treated weight is not 1.0")

    # ---- covariates
    val = pd.read_csv(os.path.join(TABLES, "step2_2_validated_cohort_2025.csv"),
                      low_memory=False)
    strm = pd.read_csv(os.path.join(TABLES, "step1_3_full_buffer_stressors_2002_2025.csv"),
                       low_memory=False)
    db = pyogrio.read_dataframe(DBUILD, columns=["Tree_ID"] + list(D_COL.values()),
                                read_geometry=False)
    c31 = pd.read_csv(os.path.join(TABLES, "step3_1_staggered_cohorts_2025.csv"),
                      usecols=["Tree_ID", "cohort", "LCZ", "func_group",
                               "bldg_cover_2002", "bldg_cover_2007",
                               "bldg_cover_2012", "bldg_cover_2017",
                               "bldg_cover_2023", "bldg_cover_2025"],
                      low_memory=False)
    anchor_ids = set(pyogrio.read_dataframe(ANCHOR, columns=["Tree_ID"],
                                            read_geometry=False)["Tree_ID"].astype("int64"))
    log(f"  anchor 2002 Tree_IDs: {len(anchor_ids):,}")

    p = w.rename(columns={"role": "role_w", "w_window": "w_it"}).copy()
    p = p.merge(matched[["Tree_ID", "Group", "X_Coord", "Y_Coord", "LCZ",
                         "LCZ_class", "func_group", "cohort"]],
                on="Tree_ID", how="left", validate="many_to_one")
    p = p.rename(columns={"role_w": "role"})
    p["start_year"] = p["window"].str.split("-").str[0].astype(int)
    p["end_year"] = p["window"].str.split("-").str[1].astype(int)
    p["n_years"] = p["end_year"] - p["start_year"]
    p["treated"] = (p["role"] == "treated").astype(int)
    p["w_control"] = np.where(p["treated"] == 1, 0.0, p["w_it"])

    p = p.merge(c31[["Tree_ID", "bldg_cover_2002", "bldg_cover_2007",
                     "bldg_cover_2012", "bldg_cover_2017", "bldg_cover_2023",
                     "bldg_cover_2025"]], on="Tree_ID", how="left",
                validate="many_to_one")
    p = p.merge(val[["Tree_ID"] + [f"H_{y}_m" for y in (2002, 2007, 2012, 2017, 2023, 2025)]
                 + [f"Vol_{y}_m" for y in (2007, 2012, 2017, 2023)]],
                on="Tree_ID", how="left", validate="many_to_one")
    p = p.merge(strm[["Tree_ID"] + [f"SVF_{y}" for y in (2002, 2007, 2012, 2017, 2023, 2025)]
                     + [f"pct_pavement_{y}" for y in (2007, 2012, 2017, 2023, 2025)]],
                on="Tree_ID", how="left", validate="many_to_one")
    p = p.merge(db, on="Tree_ID", how="left", validate="many_to_one")

    # ---- outcomes: signed first differences of measured waves only
    p["H_start_m"] = [p.at[i, f"H_{a}_m"] for i, a in zip(p.index, p["start_year"])]
    p["H_end_m"] = [p.at[i, f"H_{b}_m"] for i, b in zip(p.index, p["end_year"])]
    p["dH_it"] = (p["H_end_m"] - p["H_start_m"]) / p["n_years"]

    vstart = [f"Vol_{a}_m" if a >= 2007 else None for a in p["start_year"]]
    vend = [f"Vol_{b}_m" if b <= 2023 else None for b in p["end_year"]]
    p["Vol_start_m3"] = [p.at[i, c] if c else np.nan for i, c in zip(p.index, vstart)]
    p["Vol_end_m3"] = [p.at[i, c] if c else np.nan for i, c in zip(p.index, vend)]
    p["dV_it"] = (p["Vol_end_m3"] - p["Vol_start_m3"]) / p["n_years"]
    p["dV_flag"] = np.where(p["end_year"] > 2023,
                            "no measured 2025 volume (2023-2025 dropped)",
                            np.where(p["dV_it"].isna(), "missing hull volume", "ok"))
    p["dH_flag"] = np.where(p["dH_it"].isna(), "missing measured height", "ok")

    # ---- D_it, its lag, and the wave flags
    p["D_it"] = [p.at[i, D_COL[b]] for i, b in zip(p.index, p["end_year"])]
    p["D_start"] = [p.at[i, D_COL[a]] for i, a in zip(p.index, p["start_year"])]
    p["D_lag"] = [p.at[i, D_COL[PREV[a]]] for i, a in zip(p.index, p["start_year"])]
    p["D_flag"] = np.where(p["D_it"].isna() | p["D_lag"].isna(),
                           "no D in Dbuild layer", "ok")

    # ---- SVF_it and pavement at both ends of the window
    p["SVF_start"] = [p.at[i, f"SVF_{a}"] for i, a in zip(p.index, p["start_year"])]
    p["SVF_it"] = [p.at[i, f"SVF_{b}"] for i, b in zip(p.index, p["end_year"])]
    p["SVF_flag"] = np.where(p["SVF_it"].isna(), "missing SVF",
                             np.where(p["end_year"] == 2025,
                                      "2025 SVF modelled, not measured", "measured"))
    p["Pct_Pavement_start"] = [p.at[i, f"pct_pavement_{a}"]
                               for i, a in zip(p.index, p["start_year"])]
    p["Pct_Pavement_it"] = [p.at[i, f"pct_pavement_{b}"]
                            for i, b in zip(p.index, p["end_year"])]
    p["bldg_cover_start"] = [p.at[i, f"bldg_cover_{a}"]
                             for i, a in zip(p.index, p["start_year"])]

    # ---- deterministic 250 m grid block (EPSG:2264 feet)
    ix = np.floor(p["X_Coord"].to_numpy(dtype=float) / FT_PER_250M).astype("int64")
    iy = np.floor(p["Y_Coord"].to_numpy(dtype=float) / FT_PER_250M).astype("int64")
    p["block_ix"] = ix
    p["block_iy"] = iy
    p["block_id_250m"] = [f"B{x}_{y}" for x, y in zip(ix, iy)]

    # ---- provenance / exclusion checks
    bad_anchor = int((~p["Tree_ID"].isin(anchor_ids)).sum())
    if bad_anchor:
        raise RuntimeError(f"{bad_anchor} panel rows outside the 2002 anchor")
    if p.duplicated(["Tree_ID", "window"]).any():
        raise RuntimeError("duplicate (Tree_ID, window) in the panel")
    if p["dH_it"].notna().any():
        bad = p.loc[p["dH_it"].notna(), ["H_start_m", "H_end_m"]]
        if (bad["H_start_m"] <= 0).any() or (bad["H_end_m"] <= 0).any():
            raise RuntimeError("non-positive height outside the signed rule")
    if "first_treat_interval" in p.columns:
        raise RuntimeError("empty first_treat_interval column leaked in")

    keep = ["Tree_ID", "window", "start_year", "end_year", "n_years", "role",
            "treated", "w_it", "w_control", "cohort", "LCZ", "func_group",
            "X_Coord", "Y_Coord", "block_id_250m", "block_ix", "block_iy",
            "H_start_m", "H_end_m", "dH_it", "dH_flag",
            "Vol_start_m3", "Vol_end_m3", "dV_it", "dV_flag",
            "D_start", "D_lag", "D_it", "D_flag",
            "bldg_cover_start", "SVF_start", "SVF_it", "SVF_flag",
            "Pct_Pavement_start", "Pct_Pavement_it"]
    out = p[keep].sort_values(["window", "role", "Tree_ID"]).reset_index(drop=True)
    out.to_csv(OUT_PANEL, index=False, encoding="utf-8")
    p[["Tree_ID", "window", "role", "w_it"]].to_csv(OUT_W, index=False, encoding="utf-8")
    log(f"  wrote {OUT_PANEL} ({len(out):,} rows, {len(out.columns)} cols)")
    log(f"  wrote {OUT_W}")

    # ---- diagnostics
    log("\n== window x role ==")
    log(out.pivot_table(index="window", columns="role", values="Tree_ID",
                        aggfunc="count", fill_value=0).to_string())
    log("\n== coverage ==")
    for c in ["dH_it", "dV_it", "D_it", "D_lag", "SVF_it", "Pct_Pavement_it",
              "LCZ", "func_group", "block_id_250m"]:
        log(f"  {c:18s} {int(out[c].notna().sum()):6d} / {len(out):,} "
            f"({100*out[c].notna().mean():5.1f} %)")
    log("\n== dV by window (valid rows) ==")
    log(out.groupby("window")["dV_it"].apply(lambda s: int(s.notna().sum())).to_string())
    log("\n== dH by window (valid rows) ==")
    log(out.groupby("window")["dH_it"].apply(lambda s: int(s.notna().sum())).to_string())
    log("\n== D mean by wave (matched pool) ==")
    for y, c in D_COL.items():
        s = db[c]
        log(f"  {y}: mean {float(s.mean()):.3f}  median {float(s.median()):.3f}")
    log("\n== blocks ==")
    nb = out["block_id_250m"].nunique()
    per = out.groupby("block_id_250m")["Tree_ID"].nunique()
    log(f"  blocks {nb:,}; stems/block median {float(per.median()):.0f}, "
        f"min {int(per.min())}, max {int(per.max())}")
    log(f"  rows in blocks with >=2 stems: "
        f"{100*out['block_id_250m'].map(per).ge(2).mean():.1f} %")
    log(f"  treated stems/block median "
        f"{float(out[out.treated==1].groupby('block_id_250m')['Tree_ID'].nunique().median()):.0f}")
    log("")
    log("== coverage by role ==")
    for c in ["dH_it", "dV_it", "D_it", "D_lag", "SVF_it", "SVF_start",
              "Pct_Pavement_it", "block_id_250m"]:
        t = int(out.loc[out.treated == 1, c].notna().sum())
        cc = int(out.loc[out.treated == 0, c].notna().sum())
        nt = int((out.treated == 1).sum())
        nc = int((out.treated == 0).sum())
        log(f"  {c:18s} treated {t:6d}/{nt:,} ({100*t/nt:5.1f} %)  control "
            f"{cc:6d}/{nc:,} ({100*cc/nc:5.1f} %)")
    log("")
    log("== medians by window x role ==")
    for c in ["dH_it", "dV_it", "D_it"]:
        log(f"  {c}:")
        log(out.pivot_table(index="window", columns="role", values=c,
                            aggfunc="median").round(3).to_string())
    log("")
    log("\n== flags ==")
    for c in ["dH_flag", "dV_flag", "D_flag", "SVF_flag"]:
        log(f"  {c}: {out[c].value_counts().to_dict()}")
    log("\n== weight check ==")
    log(f"  treated w_it unique {sorted(out.loc[out.treated==1,'w_it'].unique())[:3]}")
    log(f"  control w_it min {out.loc[out.treated==0,'w_it'].min():.4f} "
        f"max {out.loc[out.treated==0,'w_it'].max():.4f} "
        f"sum {out.loc[out.treated==0,'w_it'].sum():.1f}")
    log(f"  rows by n_years: {out['n_years'].value_counts().to_dict()}")


if __name__ == "__main__":
    main()
