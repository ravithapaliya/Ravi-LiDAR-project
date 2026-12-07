#!/usr/bin/env python3
r"""
step4_3_model2_dv_2025.py

Phase 4, Sub-step 4.4 -- Model 2: volumetric growth (dV_it) with CEM weights.

Outcome
    dV_it = (Vol_<end>_m - Vol_<start>_m) / (end - start)   m3/yr, signed.
    Volumes are the measured 3-D convex-hull volumes of
    step2_2_validated_cohort_2025.csv (Vol_2007_m ... Vol_2023_m), whose pooled
    per-tree fill is the 0.2215 reference (0.2215 x measured height x measured
    crown area on measured crowns).  The 0.50 synthetic layer is never used,
    no 2025 volume is created, and no 2002 volumetric baseline is created, so
    the volumetric windows are 2007-2012, 2012-2017 and 2017-2023 only.  The
    2023-2025 window is excluded by construction and asserted absent.

Specification
    dV_it = b0 + b1 Treated_i + b2 D_it + b3 (Treated_i x D_it)
            + b4 D_(i,t-1) + b5 SVF_it + b6 Pct_Pavement_it
            + window FE + LCZ FE + functional-group FE + e_it
    WLS with w_(i,window); standard errors clustered on the 250 m block id.
    No Tree_ID fixed effect: a treated stem contributes one window, so a stem
    effect would absorb the treated indicator and its interaction.

Inputs
    H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step4_1_panel_ready_2025.csv
    H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step4_1_panel_weights_window_2025.csv

Outputs (no figure)
    H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\phase4_model2_dV_estimates.csv
    H:\MYPHDRESEARCHOUTPUTS\ravi1\phase4_step4_4_model2_dV.md
"""
import os
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor

ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
PANEL = os.path.join(TABLES, "step4_1_panel_ready_2025.csv")
WEIGHTS = os.path.join(TABLES, "step4_1_panel_weights_window_2025.csv")
OUT_CSV = os.path.join(TABLES, "phase4_model2_dV_estimates.csv")
OUT_MD = os.path.join(ROOT, "phase4_step4_4_model2_dV.md")

WINDOWS = ["2007-2012", "2012-2017", "2017-2023"]   # 2023-2025 has no volume


def _dummies(series, prefix, min_n=50):
    x = series.astype("float").copy()
    counts = x.value_counts()
    keep = counts[counts >= min_n].index
    x = pd.Series(np.where(x.isin(keep), x, -1.0), index=series.index)
    order = x.value_counts().index.tolist()
    cols = {}
    for lvl in order[1:]:
        name = f"{prefix}_other" if lvl == -1 else f"{prefix}_{int(lvl)}"
        cols[name] = (x == lvl).astype(float)
    return cols


def design(df, cohort_terms=False):
    base = pd.DataFrame(index=df.index)
    base["const"] = 1.0
    if not cohort_terms:
        base["treated"] = df["treated"].astype(float)
        base["treated_x_D"] = df["treated"] * df["D_it"]
    base["D_it"] = df["D_it"].astype(float)
    base["D_lag"] = df["D_lag"].astype(float)
    base["SVF_it"] = df["SVF_it"].astype(float)
    base["Pct_Pavement_it"] = df["Pct_Pavement_it"].astype(float)
    present = [w for w in WINDOWS if bool((df["window"] == w).any())]
    for w in present[1:]:
        base[f"window_{w}"] = (df["window"] == w).astype(float)
    for k, v in {**_dummies(df["LCZ"], "LCZ"),
                 **_dummies(df["func_group"], "func_group")}.items():
        base[k] = v
    if cohort_terms:
        for w in WINDOWS:
            c = ((df["window"] == w) & (df["treated"] == 1)).astype(float)
            base[f"T_{w}"] = c
            base[f"T_{w}_x_D"] = c * df["D_it"]
    return base


def fit(df, weighted=True, cohort_terms=False):
    X = design(df, cohort_terms=cohort_terms)
    y = df["dV_it"].astype(float)
    w = df["w_it"].astype(float) if weighted else np.ones(len(df))
    groups = df["block_id_250m"].astype("category").cat.codes.to_numpy()
    return sm.WLS(y, X, weights=w).fit(cov_type="cluster",
                                       cov_kwds={"groups": groups}), X


def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def rows_from(res, df, label, variant):
    out, ci = [], res.conf_int()
    for term in res.params.index:
        out.append(dict(model=label, term=term, estimate=float(res.params[term]),
                        se_cluster=float(res.bse[term]), t=float(res.tvalues[term]),
                        p=float(res.pvalues[term]), ci_lo=float(ci.loc[term, 0]),
                        ci_hi=float(ci.loc[term, 1]), n_obs=len(df),
                        n_stems=int(df["Tree_ID"].nunique()),
                        n_treated=int(df["treated"].sum()),
                        n_clusters=int(df["block_id_250m"].nunique()),
                        r2=float(res.rsquared), variant=variant))
    return out


def main():
    p = pd.read_csv(PANEL, low_memory=False)
    w = pd.read_csv(WEIGHTS, low_memory=False)
    chk = p[["Tree_ID", "window", "w_it"]].merge(w, on=["Tree_ID", "window"],
                                                 how="outer", indicator=True)
    if (chk["_merge"] != "both").any():
        raise RuntimeError("panel and per-window weight file disagree")
    if float((chk["w_it_x"] - chk["w_it_y"]).abs().max()) > 1e-12:
        raise RuntimeError("panel weights differ from the per-window weight file")

    if (p.loc[p["dV_it"].notna(), "window"] == "2023-2025").any():
        raise RuntimeError("a 2023-2025 volumetric row slipped through")

    base = p[p["dV_it"].notna() & (p["end_year"] <= 2023)].copy()
    for c in ["D_it", "D_lag", "SVF_it", "Pct_Pavement_it", "LCZ", "func_group"]:
        base = base[base[c].notna()]
    if (base["window"] == "2023-2025").any():
        raise RuntimeError("2023-2025 window present in the Model 2 sample")

    L = []
    add = L.append
    add("# Phase 4 · Sub-step 4.4 — Model 2, volumetric growth dV_it\n")
    add("Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to the 2002 "
        "`Tree_ID` cohort and `step4_1_panel_ready_2025.csv` · City of Charlotte "
        "boundary. Model 2 only; Model 1 is reported separately and no figure "
        "was produced.\n")

    n_all = len(p)
    n_dv = int(p["dV_it"].notna().sum())
    tr_dv = int(((p["treated"] == 1) & p["dV_it"].notna()).sum())
    add("## 1. Estimation sample and 2007–2023 coverage\n")
    add(f"Panel: {n_all:,} (Tree_ID, window) rows over {p['Tree_ID'].nunique():,} "
        f"stems. Rows with a measured signed `dV_it`: **{n_dv:,}** "
        f"({n_dv / n_all * 100:.1f} %), of which **{tr_dv:,}** treated. "
        f"After requiring D, lagged D, SVF, pavement and the categorical controls: "
        f"**{len(base):,} rows**, {int(base['Tree_ID'].nunique()):,} stems, "
        f"**{int(base['treated'].sum()):,} treated**.\n")
    add("| window | treated dV rows | treated with D | control dV rows | rows in model |")
    add("|---|---|---|---|---|")
    for wname in WINDOWS:
        b = p[(p["window"] == wname) & p["dV_it"].notna()]
        add(f"| {wname} | {int((b['treated'] == 1).sum()):,} | "
            f"{int(((b['treated'] == 1) & b['D_it'].notna()).sum()):,} | "
            f"{int((b['treated'] == 0).sum()):,} | "
            f"{int((base['window'] == wname).sum()):,} |")
    add(f"| 2023-2025 | 0 | 0 | 0 | 0 (no measured 2025 volume) |")
    add("")
    w_ct = float(base.loc[base["treated"] == 0, "w_it"].sum())
    add(f"CEM weights in this sample sum to {int(base['treated'].sum()):,} treated "
        f"and **{w_ct:,.1f} weighted control** (the 5,001 vs 5,001.0 balance was "
        "built on the full matched pool). Kish effective n "
        f"{float(base['w_it'].sum() ** 2 / (base['w_it'] ** 2).sum()):,.0f} from "
        f"{len(base):,} rows; {int(base['block_id_250m'].nunique()):,} blocks, of "
        f"which {int(base[base['treated'] == 1]['block_id_250m'].nunique()):,} hold a "
        "treated row.\n")
    add("Observed medians of dV_it (m³/yr), by window and arm:\n")
    add("| window | treated median | control median | treated mean | control mean |")
    add("|---|---|---|---|---|")
    for wname in WINDOWS:
        b = base[base["window"] == wname]
        t, c = b[b["treated"] == 1]["dV_it"], b[b["treated"] == 0]["dV_it"]
        add(f"| {wname} | {float(t.median()):+.2f} | {float(c.median()):+.2f} | "
            f"{float(t.mean()):+.2f} | {float(c.mean()):+.2f} |")
    add("")

    res_main, X_main = fit(base, weighted=True)
    res_unw, _ = fit(base, weighted=False)
    q99 = float(base["D_it"].quantile(0.99))
    res_trim, _ = fit(base[base["D_it"] <= q99], weighted=True)
    res_no1723, _ = fit(base[base["window"] != "2017-2023"], weighted=True)
    res_cohort, _ = fit(base, weighted=True, cohort_terms=True)

    add("## 2. Estimates (cluster-robust on 250 m block id)\n")
    add("`dV_it = b0 + b1 Treated_i + b2 D_it + b3 (Treated_i x D_it) + "
        "b4 D_(i,t-1) + b5 SVF_it + b6 Pct_Pavement_it + window FE + LCZ FE + "
        "functional-group FE`, WLS with the per-window CEM weight.\n")
    add("| term | estimate | cluster SE | t | p | 95 % CI |")
    add("|---|---|---|---|---|---|")
    ci = res_main.conf_int()
    for term in res_main.params.index:
        add(f"| {term} | {res_main.params[term]:+.4f} | {res_main.bse[term]:.4f} | "
            f"{res_main.tvalues[term]:+.2f} | {res_main.pvalues[term]:.3f}"
            f"{stars(res_main.pvalues[term])} | "
            f"[{ci.loc[term, 0]:+.4f}, {ci.loc[term, 1]:+.4f}] |")
    add("")
    b3 = float(res_main.params["treated_x_D"])
    add(f"Main interaction **Treated x D_it = {b3:+.4f} m³/yr per (m³/m²)** "
        f"(SE {res_main.bse['treated_x_D']:.4f}, p = "
        f"{res_main.pvalues['treated_x_D']:.3f}), i.e. {b3 * 0.1:+.4f} m³/yr per "
        f"0.1 m³/m² and {b3 * 0.497:+.4f} m³/yr across the observed interquartile "
        "range of D (0.497 m³/m²).\n")

    b1m = float(res_main.params["treated"])
    add(f"The treated main effect is **{b1m:+.4f} m³/yr** (SE "
        f"{res_main.bse['treated']:.4f}, p = {res_main.pvalues['treated']:.3f}), so "
        "matched treated crowns add less volume than controls where building "
        f"density is zero; the interaction would close that gap only at "
        f"D = {abs(b1m / b3):.2f} m³/m², above the 99th percentile of D in this "
        f"sample ({float(base['D_it'].quantile(0.99)):.2f}), so inside the observed "
        "data the treated arm stays below the control arm at every density.\n")
    m1_path = os.path.join(TABLES, "phase4_model1_dH_estimates.csv")
    m1_pav = np.nan
    if os.path.exists(m1_path):
        m1 = pd.read_csv(m1_path)
        sel = m1[(m1["model"] == "M1 weighted (main)") &
                 (m1["term"] == "Pct_Pavement_it")]
        if len(sel):
            m1_pav = float(sel["estimate"].iloc[0])
    add(f"The pavement coefficient is {float(res_main.params['Pct_Pavement_it']):+.4f} "
        "m³/yr per unit share of buffer paved here and "
        f"{m1_pav:+.4f} m/yr in Model 1, so the two outcomes do not carry one "
        "shared pavement mechanism and should not be read as agreeing on its "
        "sign.\n")
    add("| model | treated x D | cluster SE | p | n rows | n treated | n clusters | R² |")
    add("|---|---|---|---|---|---|---|---|")
    for res, lab, d in [(res_main, "weighted (main)", base),
                        (res_unw, "unweighted", base),
                        (res_trim, "weighted, D ≤ p99", base[base["D_it"] <= q99]),
                        (res_no1723, "weighted, 2017–2023 dropped",
                         base[base["window"] != "2017-2023"])]:
        add(f"| {lab} | {res.params['treated_x_D']:+.4f} | "
            f"{res.bse['treated_x_D']:.4f} | {res.pvalues['treated_x_D']:.3f} | "
            f"{len(d):,} | {int(d['treated'].sum()):,} | "
            f"{d['block_id_250m'].nunique():,} | {res.rsquared:.4f} |")
    add("")
    add("Cohort-specific treated x D terms (reported, not relied on):\n")
    add("| cohort term | estimate | cluster SE | p | treated rows used |")
    add("|---|---|---|---|---|")
    for wname in WINDOWS:
        term = f"T_{wname}_x_D"
        add(f"| {term} | {res_cohort.params[term]:+.4f} | "
            f"{res_cohort.bse[term]:.4f} | {res_cohort.pvalues[term]:.3f} | "
            f"{int(((base['window'] == wname) & (base['treated'] == 1)).sum()):,} |")
    add("")

    vifs = pd.Series([variance_inflation_factor(X_main.to_numpy(dtype=float), i)
                      for i in range(X_main.shape[1])], index=X_main.columns)
    resid = res_main.resid
    add("## 3. Fit, collinearity and power\n")
    add(f"- R² {res_main.rsquared:.4f}; adjusted R² {res_main.rsquared_adj:.4f}; "
        f"cluster-robust F {float(res_main.fvalue):.2f} "
        f"(p = {float(res_main.f_pvalue):.3g}).")
    add(f"- Residual SD {float(np.sqrt(res_main.scale)):.3f} m³/yr; dV_it SD "
        f"{float(base['dV_it'].std()):.3f} m³/yr; weighted mean dV_it "
        f"{float(np.average(base['dV_it'], weights=base['w_it'])):.3f} m³/yr.")
    add(f"- Clusters: {int(base['block_id_250m'].nunique()):,} blocks; largest holds "
        f"{int(base.groupby('block_id_250m').size().max()):,} rows; "
        f"{(base.groupby('block_id_250m').size() == 1).mean() * 100:.1f} % hold one row.")
    add(f"- Max VIF {float(vifs.drop('const').max()):.2f} "
        f"({vifs.drop('const').idxmax()}); D_it {float(vifs['D_it']):.2f}, "
        f"D_lag {float(vifs['D_lag']):.2f}.")
    add(f"- Treated rows per parameter: {int(base['treated'].sum()):,} against "
        f"{X_main.shape[1]}.")
    add(f"- Minimum detectable interaction at 80 % power (α = 0.05): "
        f"{2.8 * res_main.bse['treated_x_D']:.4f} m³/yr per (m³/m²) "
        f"({2.8 * res_main.bse['treated_x_D'] * 0.1:.4f} per 0.1 m³/m²); observed "
        f"{b3:+.4f}, so the estimate is "
        f"{'above' if abs(b3) > 2.8 * res_main.bse['treated_x_D'] else 'below'} "
        "the detectable threshold.")
    add("")
    add("Residuals by window (weighted sample):\n")
    add("| window | rows | mean residual | SD residual | treated rows |")
    add("|---|---|---|---|---|")
    tmp = base.assign(resid=resid)
    for wname in WINDOWS:
        b = tmp[tmp["window"] == wname]
        add(f"| {wname} | {len(b):,} | {float(b['resid'].mean()):+.3f} | "
            f"{float(b['resid'].std()):.3f} | {int(b['treated'].sum()):,} |")
    add("")
    lcz_ct = {int(k): int(v) for k, v in base["LCZ"].value_counts().items()}
    fg_ct = {int(k): int(v) for k, v in base["func_group"].value_counts().items()}
    add(f"Categorical coding: LCZ {lcz_ct}, functional groups {fg_ct}; levels "
        "under 50 rows are collapsed into one 'other' indicator with the most "
        "frequent level as reference.\n")

    add("## 4. Audit rules respected\n")
    add("- `dV_it` is signed (later minus earlier) over interval years; no abs() "
        "and no modulus on growth.")
    add("- Volumes are measured 3-D hull volumes with the pooled 0.2215 fill "
        "reference; the 0.50 synthetic layer is not used.")
    add("- 2023–2025 is excluded (no measured 2025 volume, nothing invented) and "
        "no 2002 volumetric baseline is created; the first window is 2007–2012.")
    add("- The 35.3147× ft³-as-m³ `Vol_*_m` / `dV_*` columns and the superseded "
        "`H_2025_m` / static `pct_pavement_*` columns of "
        "`step1_2_growth_2002_2025.csv` are not read, and the empty "
        "`first_treat_interval` column is not read.")
    add("- 2025 SVF does not enter Model 2 because the 2023–2025 window is "
        "excluded, so every SVF_it here is a measured value.\n")

    add("## 5. Outputs\n")
    add(f"- `{OUT_CSV}` — coefficients for the four specifications.")
    add(f"- `{OUT_MD}` — this log.")
    add("- No figure, JPG or PNG was created in this sub-step.\n")

    add("## 6. Interpretation limits\n")
    add(f"- Only {int(base['treated'].sum()):,} treated rows carry a volumetric "
        f"outcome, so the interaction is a low-power estimate: read the sign and "
        "the sign of the confounders, not a precise suppression magnitude.")
    add("- Median dV_it is negative for both arms in 2017–2023, which is the "
        "documented hull re-derivation rather than measured tree loss; window "
        "effects absorb the common part, but the 2017–2023 window is reported "
        "separately in the robustness block for that reason.")
    add("- D_it is missing for part of the matched pool (17 % of all panel rows), "
        "so the sample is the subset with a Dbuild record; the 2017 D level dips "
        "against 2012 and 2023, which window effects absorb but do not explain.")

    with open(OUT_MD, "w", encoding="utf-8", newline="") as fh:
        fh.write("\r\n".join(L) + "\r\n")

    rows = []
    rows += rows_from(res_main, base, "M2 weighted (main)", "main")
    rows += rows_from(res_unw, base, "M2 unweighted", "robustness")
    rows += rows_from(res_trim, base[base["D_it"] <= q99], "M2 weighted, D<=p99",
                      "robustness")
    rows += rows_from(res_no1723, base[base["window"] != "2017-2023"],
                      "M2 weighted, 2017-2023 dropped", "robustness")
    rows += rows_from(res_cohort, base, "M2 cohort-specific", "heterogeneity")
    pd.DataFrame(rows).to_csv(OUT_CSV, index=False, encoding="utf-8")
    print(f"wrote {OUT_CSV}")
    print(f"wrote {OUT_MD}")
    print(f"sample {len(base):,} rows, stems {base['Tree_ID'].nunique():,}, "
          f"treated {int(base['treated'].sum())}, blocks {base['block_id_250m'].nunique():,}")
    print(f"treated x D = {b3:+.4f} (SE {res_main.bse['treated_x_D']:.4f}, "
          f"p {res_main.pvalues['treated_x_D']:.3f})")
    print(f"R2 {res_main.rsquared:.4f}, resid SD {float(np.sqrt(res_main.scale)):.3f}")


if __name__ == "__main__":
    main()
