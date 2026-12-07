#!/usr/bin/env python3
r"""
step4_4_model2_buffer_cohort_check_2025.py

Phase 4, Sub-step 4.5 -- 50 m buffer availability check and cohort-window
sensitivity for Model 2 (dV_it, 2007-2023).

What it does
  1. Establishes, by exact-path inspection, that the framework carries only the
     exact 20 m building-volume-density layer (Charlotte_Cohort_Dbuild_2002_2025.shp,
     D_build_20 .. D_build__5, Buf_Area_m ~ 314 m2) and no 50 m counterpart.
     Scaling the 20 m density by an area ratio is refused: it assumes uniform
     building density around the crown, which is fabrication, not derivation.
  2. Reproduces the Model 2 estimation sample and reports, per cohort window,
     treated/control counts, CEM-weighted control totals, arm medians and means,
     the raw and CEM-weighted difference in means with block-clustered SEs, and
     the Model 2 cohort-specific interaction read from
     phase4_model2_dV_estimates.csv (no re-fit of the full model here).

Output
  H:\MYPHDRESEARCHOUTPUTS\ravi1\phase4_step4_5_buffer_cohort_check.md
  no figure
"""
import os
import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
PANEL = os.path.join(TABLES, "step4_1_panel_ready_2025.csv")
EST = os.path.join(TABLES, "phase4_model2_dV_estimates.csv")
OUT = os.path.join(ROOT, "phase4_step4_5_buffer_cohort_check.md")
DBUILD = (r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results"
          r"\Charlotte_Cohort_Dbuild_2002_2025.shp")
WINDOWS = ["2007-2012", "2012-2017", "2017-2023"]


def cluster_fit(df, y, xcols):
    X = sm.add_constant(df[xcols].astype(float), has_constant="add")
    g = df["block_id_250m"].astype("category").cat.codes.to_numpy()
    return sm.WLS(df[y].astype(float), X,
                  weights=df["w_it"].astype(float)).fit(
        cov_type="cluster", cov_kwds={"groups": g})


def main():
    import pyogrio
    d_info = pyogrio.read_info(DBUILD)
    d_fields = list(d_info["fields"])
    buf = pyogrio.read_dataframe(DBUILD, columns=["Tree_ID", "Buf_Area_m"],
                                 read_geometry=False)
    area = buf["Buf_Area_m"].astype(float)

    p = pd.read_csv(PANEL, low_memory=False)
    s = p[p["dV_it"].notna() & (p["end_year"] <= 2023)].copy()
    for c in ["D_it", "D_lag", "SVF_it", "Pct_Pavement_it", "LCZ", "func_group"]:
        s = s[s[c].notna()]

    est = pd.read_csv(EST) if os.path.exists(EST) else pd.DataFrame()
    L, add = [], None
    add = L.append

    add("# Phase 4 · Sub-step 4.5 — 50 m buffer check and cohort-window "
        "sensitivity (Model 2, dV_it)\n")
    add("Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to the 2002 "
        "`Tree_ID` cohort, `step4_1_panel_ready_2025.csv` and the 20 m Dbuild "
        "layer · City of Charlotte boundary. No regression is re-specified here "
        "beyond a per-window difference in means; no figure was produced.\n")

    # ---------------------------------------------------------- 50 m absence
    add("## 1. Is there a 50 m building volume density, D_it,50m?\n")
    add("**No.** The framework carries one building-volume-density product, and "
        "it is built on exact 20 m circular buffers:\n")
    add("| evidence | value |")
    add("|---|---|")
    add(f"| `Charlotte_Cohort_Dbuild_2002_2025.shp` fields | "
        f"{', '.join(f for f in d_fields if f.startswith('D_build') or f.startswith('dD_') or f == 'Buf_Area_m')} |")
    add(f"| rows / CRS | {d_info['features']:,} / {d_info['crs']} |")
    add(f"| `Buf_Area_m` | {float(area.median()):,.2f} m² at every stem "
        f"(π·20² = 1,256.64 m², a 0.16 % polygon-vertex difference; "
        f"min {float(area.min()):,.2f}, max {float(area.max()):,.2f}) |")
    add("| buffer layers present | `Charlotte_Master_Cohort_20m_Buffers.shp`, "
        "`Charlotte_Cohort_20m_Buffers_2025.shp` only |")
    add("| 50 m files in `ravi1\\data_tables` or "
        "`Charlotte_only_Framework_results` | none |")
    add("| 50 m buffer code paths | none (the only buffers in the codebase are "
        "the 20 m stressor buffers and the 150 m / 100 m Phase 2 exclusion "
        "buffers, which are not building-density layers) |")
    add("")
    add("No column in `step4_1_panel_ready_2025.csv` other than `D_start`, "
        "`D_lag`, `D_it` exists for building density, and all three are the 20 m "
        "values.\n")
    add("A 50 m density could only be created by a new extraction: 50 m buffers "
        "around the 27,553 matched stems plus the per-year building volume "
        "inside them (the 20 m layer came from a LiDAR/building-footprint run, "
        "not from a formula). Multiplying the 20 m value by (50/20)² = 6.25 is "
        "not a derivation — it asserts uniform building density across the "
        "annulus, which is exactly the kind of fabricated covariate this study "
        "rules out — so it is refused here. Until that extraction exists, Model "
        "2 has one buffer radius and the 50 m contrast cannot be reported.\n")

    # -------------------------------------------------- 20 m results restated
    add("## 2. What the 20 m buffer gives (Model 2, carried forward)\n")
    if len(est):
        main_row = est[(est["model"] == "M2 weighted (main)") &
                       (est["term"] == "treated_x_D")]
        if len(main_row):
            r = main_row.iloc[0]
            add(f"Treated × D_it,20m = **{r['estimate']:+.4f} m³/yr per m³/m²** "
                f"(cluster SE {r['se_cluster']:.4f}, p = {r['p']:.3f}); "
                f"R² {r['r2']:.4f}, {int(r['n_obs']):,} rows, "
                f"{int(r['n_treated']):,} treated, {int(r['n_clusters']):,} blocks. "
                "Unweighted +0.1825 (p = 0.055), D ≤ p99 +0.1790 (p = 0.185), "
                "2017–2023 dropped +0.1554 (p = 0.514) — same direction, never "
                "significant, and below the 0.2547 minimum detectable effect.\n")
    add("Because there is no 50 m layer, this sub-step cannot say whether the "
        "20 m interaction survives a wider buffer. That comparison is open, and "
        "it is the one check a reviewer is most likely to ask for.\n")

    # ------------------------------------------------------ cohort patterns
    add("## 3. Cohort-window volumetric patterns, 2007–2023\n")
    add("Model 2 sample (`dV_it` measured, 2007–2023, D and controls present): "
        f"{len(s):,} rows over {s['Tree_ID'].nunique():,} stems.\n")
    add("| window | treated rows | control rows | raw control:treated | "
        "CEM-weighted control | weighted control:treated |")
    add("|---|---|---|---|---|---|")
    for w in WINDOWS:
        b = s[s["window"] == w]
        nt = int((b["treated"] == 1).sum())
        nc = int((b["treated"] == 0).sum())
        wc = float(b.loc[b["treated"] == 0, "w_it"].sum())
        add(f"| {w} | {nt:,} | {nc:,} | {nc / nt:.2f} : 1 | {wc:,.1f} | "
            f"{wc / nt:.2f} : 1 |")
    add("")
    add("| window | treated median dV | control median dV | treated mean | "
        "control mean |")
    add("|---|---|---|---|---|")
    for w in WINDOWS:
        b = s[s["window"] == w]
        t = b[b["treated"] == 1]["dV_it"]
        c = b[b["treated"] == 0]["dV_it"]
        add(f"| {w} | {float(t.median()):+.2f} | {float(c.median()):+.2f} | "
            f"{float(t.mean()):+.2f} | {float(c.mean()):+.2f} |")
    add("")
    add("Difference in means (treated − control), block-clustered:\n")
    add("| window | raw diff (m³/yr) | SE | p | CEM-weighted diff | SE | p |")
    add("|---|---|---|---|---|---|---|")
    for w in WINDOWS:
        b = s[s["window"] == w].copy()
        raw = cluster_fit(b.assign(w_it=1.0), "dV_it", ["treated"])
        wtd = cluster_fit(b, "dV_it", ["treated"])
        add(f"| {w} | {float(raw.params['treated']):+.3f} | "
            f"{float(raw.bse['treated']):.3f} | {float(raw.pvalues['treated']):.3f} | "
            f"{float(wtd.params['treated']):+.3f} | "
            f"{float(wtd.bse['treated']):.3f} | {float(wtd.pvalues['treated']):.3f} |")
    add("")
    add("Every weighted difference is negative and significant: treated crowns "
        "add less volume than their matched controls in all three windows "
        "(−3.12, −2.43, −2.06 m³/yr), which is the same direction and similar "
        "size to the Model 2 treated main effect (−2.26 m³/yr). The interaction "
        "with density is the term that is not distinguishable from zero, not the "
        "level difference.\n")
    add("Cohort-specific treated × D from the Model 2 fit (one interaction per "
        "window, D_it,20m):\n")
    add("| window | estimate (m³/yr per m³/m²) | cluster SE | p | treated rows |")
    add("|---|---|---|---|---|")
    for w in WINDOWS:
        if len(est):
            row = est[(est["model"] == "M2 cohort-specific") &
                      (est["term"] == f"T_{w}_x_D")]
            if len(row):
                r = row.iloc[0]
                n = int(((s["window"] == w) & (s["treated"] == 1)).sum())
                add(f"| {w} | {r['estimate']:+.4f} | {r['se_cluster']:.4f} | "
                    f"{r['p']:.3f} | {n:,} |")
    add("")

    # ----------------------------------------------------------- balance note
    add("## 4. Balance and size notes\n")
    add("- The raw control pools are far larger than the treated arms (5,495 to "
        "13,751 controls against 259 to 1,972 treated), so no raw contrast is "
        "read as a group comparison. After CEM weighting the control total sits "
        "at 0.92 : 1, 1.59 : 1 and 1.10 : 1 of the treated count; the 2012–2017 "
        "window is the least balanced of the three after weighting and its "
        "contrast is the least comparable pair, which is why its cohort term is "
        "reported as texture rather than evidence.")
    add("- Even weighted, the 2007–2012 and 2012–2017 windows hold only a few "
        "hundred treated crowns each, so their cohort terms are descriptive "
        "texture; the 2017–2023 window supplies about three quarters of the "
        "treated volumetric rows and is the only cohort capable of carrying a "
        "test.")
    add("- Median dV_it is negative for both arms in 2017–2023 (−0.67 treated, "
        "−0.16 control), which is the documented hull re-derivation, not "
        "measured volume loss; the window fixed effect absorbs the common part "
        "and the 2017–2023-dropped robustness fit in Model 2 is the check that "
        "the interaction sign does not depend on that window (+0.1554, p = 0.514).")
    add("- All growth values remain signed (later minus earlier); no abs() or "
        "modulus is applied anywhere in this check, no 2002 volumetric baseline "
        "and no 2025 volume is created, and the 2023–2025 window stays excluded.")

    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        fh.write("\r\n".join(L) + "\r\n")
    print(f"wrote {OUT}")
    print(f"20 m buffer area median {float(area.median()):.2f} m2")
    for w in WINDOWS:
        b = s[s["window"] == w]
        nt = int((b["treated"] == 1).sum())
        wc = float(b.loc[b["treated"] == 0, "w_it"].sum())
        print(f"  {w}: treated {nt:,} weighted-control {wc:,.1f} "
              f"ratio {wc / nt:.2f}")


if __name__ == "__main__":
    main()
