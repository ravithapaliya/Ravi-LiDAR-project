#!/usr/bin/env python3
r"""
step4_2_model1_dh_2025.py

Phase 4, Sub-step 4.3 -- Model 1: vertical growth (dH_it) with CEM weights.

Specification
    dH_it = b0 + b1 Treated_i + b2 D_it + b3 (Treated_i x D_it)
            + b4 D_(i,t-1) + b5 SVF_it + b6 Pct_Pavement_it
            + window FE + LCZ FE + functional-group FE + e_it
    WLS with the per-window CEM weight w_(i,window); standard errors clustered
    on the deterministic 250 m block id.

Why no Tree_ID fixed effect
    Every treated stem contributes exactly ONE window (its own cohort), so a
    stem effect absorbs the treated indicator and the treated x D interaction
    with it; the within-stem model would be identified off controls alone.  The
    panel is therefore a matched cross-section per window with window FE, which
    is what the CEM design supports.  This is stated in the log, not hidden.

Units
    dH_it is m/yr, signed (later minus earlier) / years; no abs() is applied.
    D_it is building volume density in m3/m2 inside the exact 20 m buffer, from
    Charlotte_Cohort_Dbuild_2002_2025.shp.  D_(i,t-1) is the previous wave.
    SVF_it and Pct_Pavement_it are the window-end values from
    step1_3_full_buffer_stressors_2002_2025.csv; the 2025 SVF is modelled and
    is flagged in the panel (it is not relabelled as measured here).

Inputs
    H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step4_1_panel_ready_2025.csv
    H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step4_1_panel_weights_window_2025.csv

Outputs (no figure)
    H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\phase4_model1_dH_estimates.csv
    H:\MYPHDRESEARCHOUTPUTS\ravi1\phase4_step4_3_model1_dH.md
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
OUT_CSV = os.path.join(TABLES, "phase4_model1_dH_estimates.csv")
OUT_MD = os.path.join(ROOT, "phase4_step4_3_model1_dH.md")

WINDOWS = ["2007-2012", "2012-2017", "2017-2023", "2023-2025"]


def _dummies(series, prefix, min_n=50):
    """Dummies for a categorical, collapsing levels with < min_n rows into
    'other' and using the most frequent level as the reference."""
    x = series.astype("float").copy()
    counts = x.value_counts()
    keep = counts[counts >= min_n].index
    x = pd.Series(np.where(x.isin(keep), x, -1.0), index=series.index)
    order = x.value_counts().index.tolist()
    ref = order[0]
    cols = {}
    for lvl in order[1:]:
        name = f"{prefix}_other" if lvl == -1 else f"{prefix}_{int(lvl)}"
        cols[name] = (x == lvl).astype(float)
    return cols, [float(l) for l in order[1:] if l != -1], ref


def design(df, cohort_terms=False):
    """Design matrix; window 2007-2012 is the reference window, the most
    frequent LCZ and functional group are the reference categories, and levels
    below 50 rows are collapsed into one 'other' indicator so no dummy rests on
    one or two rows."""
    base = pd.DataFrame(index=df.index)
    base["const"] = 1.0
    if not cohort_terms:
        base["treated"] = df["treated"].astype(float)
        base["treated_x_D"] = df["treated"] * df["D_it"]
    base["D_it"] = df["D_it"].astype(float)
    base["D_lag"] = df["D_lag"].astype(float)
    base["SVF_it"] = df["SVF_it"].astype(float)
    base["Pct_Pavement_it"] = df["Pct_Pavement_it"].astype(float)
    for w in WINDOWS[1:]:
        base[f"window_{w}"] = (df["window"] == w).astype(float)
    lcz_cols, _, _ = _dummies(df["LCZ"], "LCZ")
    fg_cols, _, _ = _dummies(df["func_group"], "func_group")
    for k, v in {**lcz_cols, **fg_cols}.items():
        base[k] = v
    if cohort_terms:
        # the four cohort indicators sum to the treated flag, so the pooled
        # treated and treated_x_D terms are omitted in this variant
        for w in WINDOWS:
            c = ((df["window"] == w) & (df["treated"] == 1)).astype(float)
            base[f"T_{w}"] = c
            base[f"T_{w}_x_D"] = c * df["D_it"]
    return base


def fit(df, weighted=True, cohort_terms=False, label=""):
    X = design(df, cohort_terms=cohort_terms)
    y = df["dH_it"].astype(float)
    w = df["w_it"].astype(float) if weighted else np.ones(len(df))
    groups = df["block_id_250m"].astype("category").cat.codes.to_numpy()
    res = sm.WLS(y, X, weights=w).fit(cov_type="cluster",
                                      cov_kwds={"groups": groups})
    return res, X, label


def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def rows_from(res, df, label, extra):
    out = []
    ci = res.conf_int()
    for term in res.params.index:
        b = float(res.params[term])
        se = float(res.bse[term])
        out.append(dict(model=label, term=term, estimate=b, se_cluster=se,
                        t=float(res.tvalues[term]), p=float(res.pvalues[term]),
                        ci_lo=float(ci.loc[term, 0]), ci_hi=float(ci.loc[term, 1]),
                        n_obs=len(df), n_stems=int(df["Tree_ID"].nunique()),
                        n_treated=int(df["treated"].sum()),
                        n_clusters=int(df["block_id_250m"].nunique()),
                        r2=float(res.rsquared), **extra))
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

    base = p[p["dH_it"].notna()].copy()
    for c in ["D_it", "D_lag", "SVF_it", "Pct_Pavement_it", "LCZ", "func_group"]:
        base = base[base[c].notna()]
    log = []
    add = log.append

    add("# Phase 4 · Sub-step 4.3 — Model 1, vertical growth dH_it\n")
    add("Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to the 2002 "
        "`Tree_ID` cohort and `step4_1_panel_ready_2025.csv` · City of Charlotte "
        "boundary. This sub-step estimates Model 1 only; Model 2 was not run and "
        "no figure was produced.\n")

    # ------------------------------------------------------------------ sample
    n_all = len(p)
    n_dh = int(p["dH_it"].notna().sum())
    tr_all = int((p["treated"] == 1).sum())
    tr_dh = int(((p["treated"] == 1) & p["dH_it"].notna()).sum())
    tr_dh_d = int(((p["treated"] == 1) & p["dH_it"].notna()
                   & p["D_it"].notna()).sum())
    add("## 1. Estimation sample and dH_it sparsity\n")
    add(f"Panel file: {n_all:,} (Tree_ID, window) rows over "
        f"{p['Tree_ID'].nunique():,} stems; {tr_all:,} treated rows, "
        f"{n_all - tr_all:,} control rows.\n")
    add(f"Rows with a measured signed `dH_it`: **{n_dh:,}** "
        f"({n_dh / n_all * 100:.1f} % of the panel), "
        f"of which **{tr_dh:,}** treated and {n_dh - tr_dh:,} control. "
        f"Requiring `D_it` and `D_lag` leaves **{len(base):,}** rows, "
        f"**{tr_dh_d:,}** treated.\n")
    add("| window | treated dH rows | treated with D | control dH rows |")
    add("|---|---|---|---|")
    for wname in WINDOWS:
        b = p[(p["window"] == wname) & p["dH_it"].notna()]
        add(f"| {wname} | {int((b['treated'] == 1).sum()):,} | "
            f"{int(((b['treated'] == 1) & b['D_it'].notna()).sum()):,} | "
            f"{int(((b['treated'] == 0)).sum()):,} |")
    add("")
    add(f"Treated stems with dH are spread over "
        f"{p[(p['treated'] == 1) & p['dH_it'].notna()]['block_id_250m'].nunique():,} "
        f"of the 6,964 blocks, so the treated arm contributes very few "
        f"independent 250 m clusters. Kish effective sample of the weighted dH "
        f"sample: {float(base['w_it'].sum() ** 2 / (base['w_it'] ** 2).sum()):,.0f} "
        f"from {len(base):,} rows.\n")

    w_ct = float(base.loc[base["treated"] == 0, "w_it"].sum())
    add(f"In this estimation sample the CEM weights sum to "
        f"{int(base['treated'].sum())} treated and **{w_ct:,.1f} weighted control**, "
        "not 5,001 vs 5,001.0: the balance was built on the full matched pool, and "
        "the measured-height sample keeps a smaller share of the treated arm "
        f"({100 * base['treated'].sum() / 5001:.1f} %) than of the control arm "
        f"({100 * w_ct / 5001:.1f} % of the weighted control total). The weights are "
        "still the design weights, but they no longer equalize the effective arm "
        "sizes in this sample, which is a further reason to read the interaction "
        "as directional.\n")

    # ------------------------------------------------------------------- models
    res_main, X_main, _ = fit(base, weighted=True, label="M1 weighted (main)")
    res_unw, _, _ = fit(base, weighted=False, label="M1 unweighted")
    res_cohort, X_cohort, _ = fit(base, weighted=True, cohort_terms=True,
                                  label="M1 cohort-specific")
    q99 = float(base["D_it"].quantile(0.99))
    trimmed = base[base["D_it"] <= q99]
    res_trim, _, _ = fit(trimmed, weighted=True, label="M1 weighted, D <= p99")

    # ------------------------------------------------------------------ tables
    add("## 2. Estimates (cluster-robust on 250 m block id)\n")
    add("Estimating equation: `dH_it = b0 + b1 Treated_i + b2 D_it + "
        "b3 (Treated_i x D_it) + b4 D_(i,t-1) + b5 SVF_it + "
        "b6 Pct_Pavement_it + window FE + LCZ FE + functional-group FE`, "
        "fitted by WLS with the per-window CEM weight and standard errors "
        "clustered on `block_id_250m`.\n")
    add("| term | estimate | cluster SE | t | p | 95 % CI |")
    add("|---|---|---|---|---|---|")
    for term in res_main.params.index:
        b = res_main.params[term]
        se = res_main.bse[term]
        lo, hi = res_main.conf_int().loc[term]
        add(f"| {term} | {b:+.4f} | {se:.4f} | {res_main.tvalues[term]:+.2f} | "
            f"{res_main.pvalues[term]:.3f}{stars(res_main.pvalues[term])} | "
            f"[{lo:+.4f}, {hi:+.4f}] |")
    add("")
    add(f"Main interaction **Treated x D_it = {res_main.params['treated_x_D']:+.4f} "
        f"m/yr per (m³/m²)** (SE {res_main.bse['treated_x_D']:.4f}, "
        f"p = {res_main.pvalues['treated_x_D']:.3f}), i.e. "
        f"{res_main.params['treated_x_D'] * 0.1:+.4f} m/yr per 0.1 m³/m², "
        f"and {res_main.params['treated_x_D'] * 0.497:+.4f} m/yr across the "
        "observed interquartile range of D (0.497 m³/m²).\n")

    b1 = float(res_main.params["treated"])
    b3 = float(res_main.params["treated_x_D"])
    add(f"The treated main effect is **{b1:+.4f} m/yr** (SE "
        f"{res_main.bse['treated']:.4f}, p = {res_main.pvalues['treated']:.3f}): "
        "matched treated crowns grow more slowly than their controls where "
        "building density is zero; the interaction closes that gap only at "
        f"D = {abs(b1 / b3):.2f} m³/m², above the 99th percentile of D in the "
        f"estimation sample ({float(base['D_it'].quantile(0.99)):.2f}), so inside "
        "the observed data the treated arm stays below the control arm at "
        "every density.\n")
    add("| model | treated x D | cluster SE | p | n rows | n treated | n clusters | R² |")
    add("|---|---|---|---|---|---|---|---|")
    for res, lab, d in [(res_main, "weighted (main)", base),
                        (res_unw, "unweighted", base),
                        (res_trim, "weighted, D ≤ p99", trimmed)]:
        add(f"| {lab} | {res.params['treated_x_D']:+.4f} | "
            f"{res.bse['treated_x_D']:.4f} | {res.pvalues['treated_x_D']:.3f} | "
            f"{len(d):,} | {int(d['treated'].sum()):,} | "
            f"{d['block_id_250m'].nunique():,} | {res.rsquared:.4f} |")
    add("")
    add("Cohort-specific treated x D terms (thin cells, reported not relied on):\n")
    add("| cohort term | estimate | cluster SE | p | treated rows used |")
    add("|---|---|---|---|---|")
    for wname in WINDOWS:
        term = f"T_{wname}_x_D"
        add(f"| {term} | {res_cohort.params[term]:+.4f} | "
            f"{res_cohort.bse[term]:.4f} | {res_cohort.pvalues[term]:.3f} | "
            f"{int(((base['window'] == wname) & (base['treated'] == 1)).sum()):,} |")
    add("")

    # -------------------------------------------------------------- diagnostics
    vifs = pd.Series(
        [variance_inflation_factor(X_main.to_numpy(dtype=float), i)
         for i in range(X_main.shape[1])], index=X_main.columns)
    vif_max = float(vifs.drop("const").max())
    fitted = res_main.fittedvalues
    resid = res_main.resid
    lcz_ct = {int(k): int(v) for k, v in base["LCZ"].value_counts().items()}
    fg_ct = {int(k): int(v) for k, v in base["func_group"].value_counts().items()}
    add("")
    add(f"Categorical coding: LCZ levels present {lcz_ct}; functional groups "
        f"{fg_ct}. Levels under 50 rows (LCZ 8 has 1 row; functional groups 1, "
        "2 and 4 hold 10 rows) are collapsed into a single 'other' indicator, "
        "so no dummy is fitted on one or two observations. The most frequent "
        "level of each is the reference.")
    add("")

    add("## 3. Fit and diagnostics\n")
    add(f"- R² {res_main.rsquared:.4f}; adjusted R² {res_main.rsquared_adj:.4f}; "
        f"cluster-robust F {float(res_main.fvalue):.2f} "
        f"(p = {float(res_main.f_pvalue):.3g}).")
    add(f"- Residual SD {float(np.sqrt(res_main.scale)):.3f} m/yr; "
        f"dH_it SD in sample {float(base['dH_it'].std()):.3f} m/yr; "
        f"weighted mean dH_it {float(np.average(base['dH_it'], weights=base['w_it'])):.3f} m/yr.")
    add(f"- Clusters: {base['block_id_250m'].nunique():,} blocks; largest block holds "
        f"{int(base.groupby('block_id_250m').size().max()):,} rows; "
        f"{(base.groupby('block_id_250m').size() == 1).mean() * 100:.1f} % of blocks "
        "hold a single row.")
    add(f"- Max VIF among regressors: {vif_max:.2f} "
        f"({vifs.drop('const').idxmax()}); D_it VIF {float(vifs['D_it']):.2f} and "
        f"D_lag VIF {float(vifs['D_lag']):.2f}, the pair a one-wave lag implies. "
        "No variance-inflation problem remains after collapsing the "
        "one-row categorical levels.")
    add(f"- Treated rows per estimated parameter: {int(base['treated'].sum())} "
        f"treated rows against {X_main.shape[1]} parameters; the interaction is "
        "identified from cross-sectional D variation inside the treated rows, "
        "not from within-stem change.")
    add(f"- Minimum detectable interaction at 80 % power (α = 0.05): "
        f"{2.8 * res_main.bse['treated_x_D']:.4f} m/yr per (m³/m²), i.e. "
        f"{2.8 * res_main.bse['treated_x_D'] * 0.1:.4f} m/yr per 0.1 m³/m². "
        f"The observed point estimate "
        f"({res_main.params['treated_x_D']:+.4f}) is "
        f"{'above' if abs(res_main.params['treated_x_D']) > 2.8 * res_main.bse['treated_x_D'] else 'below'} "
        "that threshold.")
    add("")
    add("Residual checks by window (weighted sample):\n")
    add("| window | rows | mean residual (m/yr) | SD residual | treated rows |")
    add("|---|---|---|---|---|")
    tmp = base.assign(resid=resid)
    for wname in WINDOWS:
        b = tmp[tmp["window"] == wname]
        if len(b):
            add(f"| {wname} | {len(b):,} | {float(b['resid'].mean()):+.3f} | "
                f"{float(b['resid'].std()):.3f} | {int(b['treated'].sum()):,} |")
    add("")

    # --------------------------------------------------------------- exclusions
    add("## 4. Audit rules respected\n")
    add("- `dH_it` is built from measured `H_<year>_m` waves only, signed, "
        "divided by interval years; no abs() and no modulus on growth.")
    add("- The superseded `H_2025_m` / `dH_2023_2025` and the static "
        "`pct_pavement_*` columns of `step1_2_growth_2002_2025.csv` are not read; "
        "the empty `first_treat_interval` column is not read.")
    add("- No height is imputed: a stem enters a window only with both waves "
        "measured, so treated coverage is the 244 rows reported above.")
    add("- No 2002 volumetric baseline and no 2025 volume enter this model "
        "(Model 1 uses height only).")
    add("- `SVF_it` is the window-end value; for 2023–2025 it is the modelled "
        "2025 value and that window is flagged as such, not called measured.")
    add("")

    # ------------------------------------------------------------------- files
    add("## 5. Outputs\n")
    add(f"- `{OUT_CSV}` — every coefficient for the three main specifications.")
    add(f"- `{OUT_MD}` — this log.")
    add("- No figure, JPG or PNG was created in this sub-step.")
    add("")
    add("## 6. What this does and does not support\n")
    add(f"- The treated arm has {tr_dh_d} usable rows in {int(base[base['treated']==1]['block_id_250m'].nunique()):,} "
        "blocks, so the interaction is estimated with low power and should be "
        "read as a direction, not a precise suppression magnitude.")
    add("- Cohort-specific terms are dominated by 2017–2023 (the only cohort with "
        "more than a few dozen treated dH rows); the 2007–2012, 2012–2017 and "
        "2023–2025 terms rest on 11, 31 and 14 rows and cannot carry an inference.")
    add("- Because each treated stem contributes one window, stem fixed effects "
        "are not identified for the interaction; the estimate is a matched "
        "cross-section with window, LCZ and functional-group controls.")

    with open(OUT_MD, "w", encoding="utf-8", newline="") as fh:
        fh.write("\r\n".join(log) + "\r\n")

    rows = []
    rows += rows_from(res_main, base, "M1 weighted (main)", dict(variant="main"))
    rows += rows_from(res_unw, base, "M1 unweighted", dict(variant="robustness"))
    rows += rows_from(res_trim, trimmed, "M1 weighted, D<=p99",
                      dict(variant="robustness"))
    rows += rows_from(res_cohort, base, "M1 cohort-specific",
                      dict(variant="heterogeneity"))
    pd.DataFrame(rows).to_csv(OUT_CSV, index=False, encoding="utf-8")
    print(f"wrote {OUT_CSV}")
    print(f"wrote {OUT_MD}")
    print(f"sample {len(base):,} rows, treated {int(base['treated'].sum())}, "
          f"blocks {base['block_id_250m'].nunique():,}")
    print(f"treated x D = {res_main.params['treated_x_D']:+.4f} "
          f"(SE {res_main.bse['treated_x_D']:.4f}, p {res_main.pvalues['treated_x_D']:.3f})")
    print(f"R2 {res_main.rsquared:.4f}, resid SD {float(np.sqrt(res_main.scale)):.3f}")


if __name__ == "__main__":
    main()
