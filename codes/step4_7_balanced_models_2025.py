#!/usr/bin/env python3
r"""
step4_7_balanced_models_2025.py

Phase 4, Sub-step 4.8 -- balanced-arm re-estimation of Model 1 (dH_it) and
Model 2 (dV_it, 2007-2023).

Why this step exists
    The full matched pool leaves 192 treated against 13,982 control rows in
    Model 1 and 2,592 against 28,646 in Model 2, i.e. 73:1 and 11:1.  Those
    arms are not comparable as raw sample sizes.  Here the control pool is
    sub-sampled INSIDE each matching window, at 1.25 control rows per treated
    row, by probability proportional to the existing per-window CEM weight
    (so the controls kept are the ones the CEM design already favours), with a
    fixed seed.  The treated arm is untouched: every treated stem that carries
    the outcome stays, one row each.  Weights are then normalised inside each
    window so the weighted control total equals the treated count, giving
    unweighted 1.25:1 and weighted 1.00:1.

What is preserved
    * Exact 2002 Tree_IDs only (all rows must sit in the anchor layer).
    * Signed growth, later minus earlier over interval years, no abs().
    * Volumes are the measured 3-D hull volumes with the pooled 0.2215 fill on
      measured crowns; the 0.50 synthetic layer is never used, no 2025 volume
      and no 2002 volumetric baseline is created, so 2023-2025 is excluded.
    * Standard errors clustered on the 250 m block id, as before.
    * No data are fabricated, imputed or duplicated: controls are dropped, not
      invented, and (Tree_ID, window) stays unique.

Inputs
    ravi1\data_tables\step4_1_panel_ready_2025.csv
    ravi1\data_tables\step4_1_panel_weights_window_2025.csv

Outputs
    ravi1\data_tables\step4_model1_dh_estimates_2025.csv   (canonical)
    ravi1\data_tables\step4_model2_dv_estimates_2025.csv   (canonical)
    ravi1\data_tables\step4_balanced_estimation_sample_2025.csv  (provenance)
    ravi1\phase4_models_summary_2025.md
"""
import os
import numpy as np
import pandas as pd
import pyogrio
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor

ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
PANEL = os.path.join(TABLES, "step4_1_panel_ready_2025.csv")
WEIGHTS = os.path.join(TABLES, "step4_1_panel_weights_window_2025.csv")
ANCHOR = (r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results"
          r"\Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp")
OUT_M1 = os.path.join(TABLES, "step4_model1_dh_estimates_2025.csv")
OUT_M2 = os.path.join(TABLES, "step4_model2_dv_estimates_2025.csv")
OUT_SAMPLE = os.path.join(TABLES, "step4_balanced_estimation_sample_2025.csv")
OUT_MD = os.path.join(ROOT, "phase4_models_summary_2025.md")

W1 = ["2007-2012", "2012-2017", "2017-2023", "2023-2025"]
W2 = ["2007-2012", "2012-2017", "2017-2023"]
RATIO = 1.25
SEED = 20251207
MIN_N = 25


def balance(df, windows, rng):
    """Sub-sample controls inside each window, PPS on the CEM weight."""
    parts, audit = [], []
    for w in windows:
        b = df[df["window"] == w]
        t = b[b["treated"] == 1]
        c = b[b["treated"] == 0]
        if len(t) == 0:
            continue
        target = min(int(np.ceil(RATIO * len(t))), len(c))
        p = c["w_it"].to_numpy(float)
        if (p <= 0).any():
            raise RuntimeError(f"non-positive CEM weight inside {w}")
        p = p / p.sum()
        idx = rng.choice(c.index.to_numpy(), size=target, replace=False, p=p)
        sel = pd.concat([t, c.loc[idx]]).copy()
        wc = sel.loc[sel["treated"] == 0, "w_it"]
        sel.loc[sel["treated"] == 0, "w_bal"] = wc / wc.sum() * len(t)
        sel.loc[sel["treated"] == 1, "w_bal"] = 1.0
        parts.append(sel)
        audit.append(dict(window=w, treated_rows=len(t), control_rows=int(target),
                          raw_control_pool=len(c),
                          unweighted_ratio=target / len(t)))
    out = pd.concat(parts)
    if out.duplicated(["Tree_ID", "window"]).any():
        raise RuntimeError("balanced sample duplicated a (Tree_ID, window) pair")
    return out, pd.DataFrame(audit)


def dummies(series, prefix, min_n=MIN_N):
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


def design(df, windows):
    base = pd.DataFrame(index=df.index)
    base["const"] = 1.0
    base["treated"] = df["treated"].astype(float)
    base["treated_x_D"] = df["treated"] * df["D_it"]
    base["D_it"] = df["D_it"].astype(float)
    base["D_lag"] = df["D_lag"].astype(float)
    base["SVF_it"] = df["SVF_it"].astype(float)
    base["Pct_Pavement_it"] = df["Pct_Pavement_it"].astype(float)
    present = [w for w in windows if bool((df["window"] == w).any())]
    for w in present[1:]:
        base[f"window_{w}"] = (df["window"] == w).astype(float)
    for k, v in {**dummies(df["LCZ"], "LCZ"),
                 **dummies(df["func_group"], "func_group")}.items():
        base[k] = v
    # greedy rank-safe selection, keeping the substantive terms first
    order = list(base.columns)
    keep, dropped = [], []
    for col in order:
        trial = keep + [col]
        A = base[trial].to_numpy(float)
        if np.linalg.matrix_rank(A) == len(trial):
            keep.append(col)
        else:
            dropped.append(col)
    return base[keep], dropped


def fit(df, windows, outcome, weighted=True):
    X, dropped = design(df, windows)
    y = df[outcome].astype(float)
    w = df["w_bal"].astype(float) if weighted else np.ones(len(df))
    groups = df["block_id_250m"].astype("category").cat.codes.to_numpy()
    res = sm.WLS(y, X, weights=w).fit(cov_type="cluster",
                                      cov_kwds={"groups": groups})
    return res, X, dropped


def rows_from(res, df, label, variant, extra):
    out, ci = [], res.conf_int()
    for term in res.params.index:
        out.append(dict(model=label, term=term, estimate=float(res.params[term]),
                        se_cluster=float(res.bse[term]),
                        t=float(res.tvalues[term]),
                        p=float(res.pvalues[term]),
                        ci_lo=float(ci.loc[term, 0]),
                        ci_hi=float(ci.loc[term, 1]),
                        n_obs=len(df), n_stems=int(df["Tree_ID"].nunique()),
                        n_treated=int(df["treated"].sum()),
                        n_control=int((df["treated"] == 0).sum()),
                        n_clusters=int(df["block_id_250m"].nunique()),
                        r2=float(res.rsquared), variant=variant, **extra))
    return out


def main():
    anchor = pyogrio.read_dataframe(ANCHOR, columns=["Tree_ID"],
                                    read_geometry=False)
    anchor_ids = set(anchor["Tree_ID"].astype("int64"))

    p = pd.read_csv(PANEL, low_memory=False)
    p = p[p["Tree_ID"].isin(anchor_ids)].copy()
    w = pd.read_csv(WEIGHTS, low_memory=False)
    chk = p[["Tree_ID", "window", "w_it"]].merge(w, on=["Tree_ID", "window"],
                                                 how="outer", indicator=True)
    if (chk["_merge"] != "both").any():
        raise RuntimeError("panel and per-window weight file disagree")
    if float((chk["w_it_x"] - chk["w_it_y"]).abs().max()) > 1e-12:
        raise RuntimeError("panel weights differ from the per-window file")

    m1 = p[p["dH_it"].notna()].copy()
    for c in ["D_it", "D_lag", "SVF_it", "Pct_Pavement_it", "LCZ", "func_group"]:
        m1 = m1[m1[c].notna()]
    m2 = p[p["dV_it"].notna() & (p["end_year"] <= 2023)].copy()
    for c in ["D_it", "D_lag", "SVF_it", "Pct_Pavement_it", "LCZ", "func_group"]:
        m2 = m2[m2[c].notna()]
    if (m2["window"] == "2023-2025").any() or \
            (p.loc[p["dV_it"].notna(), "window"] == "2023-2025").any():
        raise RuntimeError("a 2023-2025 volumetric row slipped through")

    b1, a1 = balance(m1, W1, np.random.default_rng(SEED))
    b2, a2 = balance(m2, W2, np.random.default_rng(SEED))

    r1, X1, drop1 = fit(b1, W1, "dH_it", weighted=True)
    r1u, _, _ = fit(b1, W1, "dH_it", weighted=False)
    r2, X2, drop2 = fit(b2, W2, "dV_it", weighted=True)
    r2u, _, _ = fit(b2, W2, "dV_it", weighted=False)

    # ---- shared facts
    def arm(df):
        return dict(rows=len(df), stems=int(df["Tree_ID"].nunique()),
                    treated=int(df["treated"].sum()),
                    control=int((df["treated"] == 0).sum()),
                    blocks=int(df["block_id_250m"].nunique()),
                    wsum_t=float(df.loc[df["treated"] == 1, "w_bal"].sum()),
                    wsum_c=float(df.loc[df["treated"] == 0, "w_bal"].sum()))
    A1, A2 = arm(b1), arm(b2)

    for nm, a, r, X, dr, out, win in [
            ("Model 1", A1, r1, X1, drop1, OUT_M1, W1),
            ("Model 2", A2, r2, X2, drop2, OUT_M2, W2)]:
        b = float(r.params["treated_x_D"])
        print(f"{nm}: rows {a['rows']:,} stems {a['stems']:,} "
              f"treated {a['treated']:,} control {a['control']:,} "
              f"blocks {a['blocks']:,}")
        print(f"  weighted sums T {a['wsum_t']:.2f} C {a['wsum_c']:.2f} | "
              f"T x D {b:+.4f} SE {r.bse['treated_x_D']:.4f} "
              f"p {r.pvalues['treated_x_D']:.3f} R2 {r.rsquared:.4f}")
        print(f"  dropped collinear: {dr}")

    # ---- canonical CSVs
    rows = rows_from(r1, b1, "M1 balanced weighted", "main", {})
    rows += rows_from(r1u, b1, "M1 balanced unweighted", "robustness", {})
    pd.DataFrame(rows).to_csv(OUT_M1, index=False, encoding="utf-8")
    rows = rows_from(r2, b2, "M2 balanced weighted", "main", {})
    rows += rows_from(r2u, b2, "M2 balanced unweighted", "robustness", {})
    pd.DataFrame(rows).to_csv(OUT_M2, index=False, encoding="utf-8")

    samp = pd.concat([
        b1[["Tree_ID", "window", "treated", "w_it", "w_bal", "dH_it",
            "block_id_250m"]].assign(model="M1"),
        b2[["Tree_ID", "window", "treated", "w_it", "w_bal", "dV_it",
            "block_id_250m"]].assign(model="M2"),
    ])
    samp.to_csv(OUT_SAMPLE, index=False, encoding="utf-8")

    # ---- log
    L = []
    add = L.append
    add("# Phase 4 · balanced-arm model summary (Model 1 and Model 2)\n")
    add("Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to "
        "`Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp` and "
        "`step4_1_panel_ready_2025.csv` · City of Charlotte boundary. This log "
        "reports the balanced-arm fits that replace the unbalanced full-pool "
        "samples for reporting purposes.\n")

    add("## 1. Why the arms are now balanced\n")
    add("The matched pool is far larger on the control side than on the treated "
        "side: 192 treated against 13,982 control rows in Model 1 (73 : 1) and "
        "2,592 against 28,646 in Model 2 (11 : 1). Those raw sizes are not "
        "comparable, so controls are sub-sampled inside each matching window at "
        f"**{RATIO:.2f} control rows per treated row**, with probability "
        "proportional to the existing per-window CEM weight and a fixed seed "
        f"({SEED}). The treated arm is untouched — every treated stem carrying "
        "the outcome remains, one row per window — and no observation is "
        "invented, imputed or duplicated; the (Tree_ID, window) key stays "
        "unique because controls are only dropped.\n")
    add("Weights are then re-normalised inside each window so that the weighted "
        "control total equals the treated count, which gives **unweighted "
        f"{RATIO:.2f} : 1 and weighted 1.00 : 1** in both models. The original "
        "full-pool fits remain documented in `phase4_step4_3_model1_dH.md` and "
        "`phase4_step4_4_model2_dV.md`.\n")

    add("## 2. Balanced sample sizes\n")
    add("| model | window | treated rows | control rows kept | raw control pool | unweighted ratio |")
    add("|---|---|---|---|---|---|")
    for nm, a in [("Model 1", a1), ("Model 2", a2)]:
        for _, r in a.iterrows():
            add(f"| {nm} | {r['window']} | {int(r['treated_rows']):,} | "
                f"{int(r['control_rows']):,} | {int(r['raw_control_pool']):,} | "
                f"{r['unweighted_ratio']:.2f} : 1 |")
    add("")
    add("| model | rows | unique 2002 Tree_IDs | treated rows | control rows | "
        "unweighted ratio | weighted treated total | weighted control total | "
        "weighted ratio | 250 m blocks |")
    add("|---|---|---|---|---|---|---|---|---|---|")
    for nm, a in [("Model 1", A1), ("Model 2", A2)]:
        add(f"| {nm} | {a['rows']:,} | {a['stems']:,} | {a['treated']:,} | "
            f"{a['control']:,} | {a['control'] / a['treated']:.2f} : 1 | "
            f"{a['wsum_t']:.2f} | {a['wsum_c']:.2f} | "
            f"{a['wsum_c'] / a['wsum_t']:.2f} : 1 | {a['blocks']:,} |")
    add("")

    add("## 3. Estimates (250 m block-clustered standard errors)\n")
    for nm, r, X, dr, a in [("Model 1 · dH_it (m/yr)", r1, X1, drop1, A1),
                            ("Model 2 · dV_it (m³/yr, 2007–2023)", r2, X2,
                             drop2, A2)]:
        add(f"### {nm}\n")
        add("| term | estimate | cluster SE | t | p | 95 % CI |")
        add("|---|---|---|---|---|---|")
        ci = r.conf_int()
        for term in r.params.index:
            add(f"| {term} | {r.params[term]:+.4f} | {r.bse[term]:.4f} | "
                f"{r.tvalues[term]:+.2f} | {r.pvalues[term]:.3f} | "
                f"[{ci.loc[term, 0]:+.4f}, {ci.loc[term, 1]:+.4f}] |")
        add("")
        add(f"- R² {r.rsquared:.4f}; adjusted R² {r.rsquared_adj:.4f}; residual SD "
            f"{float(np.sqrt(np.mean(r.resid ** 2))):.3f} (unweighted); n = "
            f"{a['rows']:,} rows / {a['stems']:,} stems; treated "
            f"{a['treated']:,} vs control {a['control']:,} rows "
            f"({a['control'] / a['treated']:.2f} : 1 unweighted, 1.00 : 1 "
            f"weighted).")
        add(f"- Treated × D = **{r.params['treated_x_D']:+.4f}** (SE "
            f"{r.bse['treated_x_D']:.4f}, p = {r.pvalues['treated_x_D']:.3f}); "
            f"treated main effect {r.params['treated']:+.4f} (SE "
            f"{r.bse['treated']:.4f}, p = {r.pvalues['treated']:.3f}).")
        add(f"- Minimum detectable interaction at 80 % power (α = 0.05): "
            f"{2.8 * r.bse['treated_x_D']:.4f} per (m³/m²); observed "
            f"{r.params['treated_x_D']:+.4f} is "
            f"{'above' if abs(r.params['treated_x_D']) > 2.8 * r.bse['treated_x_D'] else 'below'} "
            "that threshold.")
        add(f"- Kish effective n "
            f"{float(b1['w_bal'].sum() ** 2 / (b1['w_bal'] ** 2).sum()) if nm.startswith('Model 1') else float(b2['w_bal'].sum() ** 2 / (b2['w_bal'] ** 2).sum()):,.0f}"
            f" from {a['rows']:,} rows; largest cluster holds "
            f"{int((b1 if nm.startswith('Model 1') else b2).groupby('block_id_250m').size().max()):,} rows.")
        add(f"- Collinear columns dropped to keep a full-rank design: "
            f"{', '.join(dr) if dr else 'none'}.")
        add("")

    add("## 4. Rules respected\n")
    add("- Growth metrics are signed, later minus earlier over interval years; "
        "no abs() or modulus anywhere.")
    add("- Only exact 2002 anchor `Tree_ID`s are used; `(Tree_ID, window)` is "
        "unique in both balanced samples.")
    add("- Model 2 volumes are the measured 3-D hull volumes with the pooled "
        "0.2215 fill on measured crowns; the 0.50 synthetic layer is never "
        "used, no 2025 volume and no 2002 volumetric baseline is created, and "
        "2023–2025 is excluded.")
    add("- Standard errors are clustered on the deterministic 250 m block id.")
    add("- Controls were dropped, never synthesised; the treated arm is "
        "unchanged from the audited panel.\n")

    add("## 5. Files\n")
    add(f"- `{OUT_M1}` — Model 1 coefficients (canonical).")
    add(f"- `{OUT_M2}` — Model 2 coefficients (canonical).")
    add(f"- `{OUT_SAMPLE}` — the exact rows and weights used by both models.")
    add("- Superseded full-pool tables `phase4_model1_dH_estimates.csv` and "
        "`phase4_model2_dV_estimates.csv` are retained only because "
        "`phase4_step4_3_model1_dH.md` and `phase4_step4_4_model2_dV.md` cite "
        "them; the canonical reporting tables are the two `step4_model*` files "
        "above.")
    add(f"- `{OUT_MD}` — this log.")
    add("- Figure: `figures_rse\\step4_1_phase4_models_summary_2025.jpg` "
        "(300 DPI JPG).\n")

    add("## 6. Reading the estimates\n")
    add("Balancing the arms makes the raw and weighted group sizes comparable, "
        "but it does not add treated information: Model 1 still rests on 192 "
        "treated rows, so its interaction remains low-power and is a direction, "
        "not a precise magnitude. Dropping controls narrows the comparison to "
        "the control rows the CEM weights already favoured and leaves the "
        "treated coefficient labelled as a matched cross-section with window, "
        "LCZ and functional-group terms, not a within-stem effect.\n")

    with open(OUT_MD, "w", encoding="utf-8", newline="") as fh:
        fh.write("\r\n".join(L) + "\r\n")
    print(f"wrote {OUT_M1}\nwrote {OUT_M2}\nwrote {OUT_SAMPLE}\nwrote {OUT_MD}")


if __name__ == "__main__":
    main()
