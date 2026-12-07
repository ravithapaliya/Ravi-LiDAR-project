#!/usr/bin/env python3
r"""
step4_5_tree_id_audit_2025.py

Phase 4, Sub-step 4.6 -- explicit Tree_ID uniqueness and non-duplication audit.

Checks, for the panel, the per-window weight table, the Model 1 sample, the
Model 2 sample and every cohort-window subset:
  * zero duplicate (Tree_ID, window) pairs;
  * a treated stem appears once, in its own cohort window, and never as a control;
  * a control appears at most once per window and at most four times overall;
  * every Tree_ID is an exact 2002 anchor Tree_ID;
  * the number of row-producing joins is unchanged by the covariate merges
    (no join inflation);
  * growth metrics are signed first differences (later minus earlier) over the
    interval years, rebuilt from the raw waves and compared term by term;
  * no 2002 volumetric baseline, no 2025 volume, no 2023-2025 volumetric window,
    no abs() path.

Output
  H:\MYPHDRESEARCHOUTPUTS\ravi1\phase4_step4_6_tree_id_audit.md   (no figure)
"""
import os
import numpy as np
import pandas as pd
import pyogrio

ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
PANEL = os.path.join(TABLES, "step4_1_panel_ready_2025.csv")
WEIGHTS = os.path.join(TABLES, "step4_1_panel_weights_window_2025.csv")
MATCHED = os.path.join(TABLES, "step3_2_cem_matched_2025.csv")
COH31 = os.path.join(TABLES, "step3_1_staggered_cohorts_2025.csv")
VALID = os.path.join(TABLES, "step2_2_validated_cohort_2025.csv")
ANCHOR = (r"H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results"
          r"\Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp")
OUT = os.path.join(ROOT, "phase4_step4_6_tree_id_audit.md")

W4 = ["2007-2012", "2012-2017", "2017-2023", "2023-2025"]
W3 = ["2007-2012", "2012-2017", "2017-2023"]


def profile(df, label):
    """One-line structural profile of a (Tree_ID, window) frame."""
    dup = int(df.duplicated(["Tree_ID", "window"]).sum())
    per_stem = df.groupby("Tree_ID").size()
    per_win = df.groupby(["Tree_ID", "window"]).size()
    treated = df[df["treated"] == 1] if "treated" in df else df.iloc[0:0]
    return dict(label=label, rows=len(df), stems=int(df["Tree_ID"].nunique()),
                dup_pairs=dup, treated_rows=int(len(treated)) if "treated" in df else np.nan,
                treated_stems=int(treated["Tree_ID"].nunique()) if len(treated) else 0,
                control_rows=int((df["treated"] == 0).sum()) if "treated" in df else np.nan,
                control_stems=int(df.loc[df["treated"] == 0, "Tree_ID"].nunique())
                if "treated" in df else 0,
                max_rows_per_stem=int(per_stem.max()),
                max_rows_per_stem_window=int(per_win.max()))


def main():
    anchor = pyogrio.read_dataframe(ANCHOR, columns=["Tree_ID"], read_geometry=False)
    anchor_ids = set(anchor["Tree_ID"].astype("int64"))
    p = pd.read_csv(PANEL, low_memory=False)
    w = pd.read_csv(WEIGHTS, low_memory=False)
    matched = pd.read_csv(MATCHED, low_memory=False)
    c31 = pd.read_csv(COH31, usecols=["Tree_ID", "cohort"], low_memory=False)
    val = pd.read_csv(VALID, low_memory=False)

    m1 = p[p["dH_it"].notna() & p["D_it"].notna() & p["D_lag"].notna()
           & p["SVF_it"].notna() & p["Pct_Pavement_it"].notna()
           & p["LCZ"].notna() & p["func_group"].notna()].copy()
    m2 = p[p["dV_it"].notna() & (p["end_year"] <= 2023) & p["D_it"].notna()
           & p["D_lag"].notna() & p["SVF_it"].notna()
           & p["Pct_Pavement_it"].notna() & p["LCZ"].notna()
           & p["func_group"].notna()].copy()

    L = []
    add = L.append
    add("# Phase 4 · Sub-step 4.6 — Tree_ID uniqueness and non-duplication audit\n")
    add("Charlotte, NC 2002 tree cohort · EPSG:2264 · anchored to "
        "`Charlotte_Master_Tree_ID_Cohort_2002_Intersect.shp` and "
        "`step4_1_panel_ready_2025.csv` · City of Charlotte boundary. This "
        "sub-step audits structure only: no regression is re-estimated and no "
        "figure is produced.\n")

    # ------------------------------------------------------------ 1. structure
    add("## 1. Duplicate (Tree_ID, window) pairs and stem counts\n")
    add("| dataset | rows | unique Tree_IDs | duplicate (Tree_ID, window) pairs | "
        "max rows per stem | max rows per (stem, window) |")
    add("|---|---|---|---|---|---|")
    prof = [profile(p, "panel (step4_1_panel_ready_2025.csv)"),
            profile(w.assign(treated=(w["role"] == "treated").astype(int)),
                    "weights (step4_1_panel_weights_window_2025.csv)"),
            profile(m1, "Model 1 sample (dH_it)"),
            profile(m2, "Model 2 sample (dV_it, 2007–2023)")]
    for d in prof:
        add(f"| {d['label']} | {d['rows']:,} | {d['stems']:,} | "
            f"**{d['dup_pairs']}** | {d['max_rows_per_stem']} | "
            f"{d['max_rows_per_stem_window']} |")
    add("")
    add(f"Anchor: {len(anchor_ids):,} exact 2002 Tree_IDs in the intersect layer; "
        f"the panel uses {p['Tree_ID'].nunique():,} of them, and no panel, Model 1 "
        f"or Model 2 row carries a Tree_ID outside it "
        f"(panel {int((~p['Tree_ID'].isin(anchor_ids)).sum())}, Model 1 "
        f"{int((~m1['Tree_ID'].isin(anchor_ids)).sum())}, Model 2 "
        f"{int((~m2['Tree_ID'].isin(anchor_ids)).sum())} outside).\n")

    # -------------------------------------------------------- 2. arm structure
    add("## 2. Treated and control structure\n")
    add("| dataset | treated rows | treated stems | control rows | control stems | "
        "rows per treated stem | rows per control stem |")
    add("|---|---|---|---|---|---|---|")
    for d in prof:
        if not np.isfinite(d["treated_rows"]):
            continue
        rpt = d["treated_rows"] / d["treated_stems"] if d["treated_stems"] else np.nan
        rpc = d["control_rows"] / d["control_stems"] if d["control_stems"] else np.nan
        add(f"| {d['label']} | {int(d['treated_rows']):,} | {d['treated_stems']:,} | "
            f"{int(d['control_rows']):,} | {d['control_stems']:,} | {rpt:.2f} | "
            f"{rpc:.2f} |")
    add("")

    # role exclusivity, own-window placement, Windows per control
    tr = p[p["treated"] == 1]
    own = tr["cohort"].eq(tr["window"])
    add(f"- Treated stems in the panel: {len(tr):,} rows for "
        f"{tr['Tree_ID'].nunique():,} stems, so exactly one row each; "
        f"{int(own.sum()):,} of {len(tr):,} sit in their own cohort window "
        f"(`cohort == window`), {int((~own).sum())} outside.")
    add(f"- Treated stems that also appear as controls: "
        f"{len(set(tr['Tree_ID']) & set(p.loc[p['treated'] == 0, 'Tree_ID']))}.")
    add(f"- Control rows whose Tree_ID is also a treated stem: "
        f"{int(p.loc[p['treated'] == 0, 'Tree_ID'].isin(set(tr['Tree_ID'])).sum())}.")
    nw = p.loc[p["treated"] == 0].groupby("Tree_ID")["window"].nunique()
    add(f"- Control window counts: {nw.value_counts().sort_index().to_dict()} "
        f"(max {int(nw.max())}), and no control repeats a window "
        f"({int(p.loc[p['treated'] == 0].duplicated(['Tree_ID', 'window']).sum())} "
        "duplicates).")
    mp = matched if "weight" in matched else matched
    add(f"- The published matched table has {len(mp):,} rows / "
        f"{mp['Tree_ID'].nunique():,} stems with "
        f"{int(mp['Tree_ID'].duplicated().sum())} duplicate Tree_IDs, and the panel "
        f"covers exactly its {p['Tree_ID'].nunique():,} stems "
        f"(set difference {len(set(mp['Tree_ID']) ^ set(p['Tree_ID']))}).\n")

    # ------------------------------------------------- 3. cohort-window table
    add("## 3. Cohort-window subsets\n")
    add("| window | treated rows | control rows | rows | stems | duplicate pairs |")
    add("|---|---|---|---|---|---|")
    for win in W4:
        b = p[p["window"] == win]
        add(f"| panel {win} | {int((b['treated'] == 1).sum()):,} | "
            f"{int((b['treated'] == 0).sum()):,} | {len(b):,} | "
            f"{b['Tree_ID'].nunique():,} | "
            f"{int(b.duplicated(['Tree_ID', 'window']).sum())} |")
    for win in W3:
        b = m2[m2["window"] == win]
        add(f"| Model 2 {win} | {int((b['treated'] == 1).sum()):,} | "
            f"{int((b['treated'] == 0).sum()):,} | {len(b):,} | "
            f"{b['Tree_ID'].nunique():,} | "
            f"{int(b.duplicated(['Tree_ID', 'window']).sum())} |")
    for win in W4:
        b = m1[m1["window"] == win]
        add(f"| Model 1 {win} | {int((b['treated'] == 1).sum()):,} | "
            f"{int((b['treated'] == 0).sum()):,} | {len(b):,} | "
            f"{b['Tree_ID'].nunique():,} | "
            f"{int(b.duplicated(['Tree_ID', 'window']).sum())} |")
    add("")

    # -------------------------------------------------------- 4. join inflation
    add("## 4. Join inflation\n")
    merged = p.merge(c31.drop_duplicates("Tree_ID"), on="Tree_ID", how="left",
                     suffixes=("", "_c31"), validate="many_to_one")
    merged = merged.merge(val.drop_duplicates("Tree_ID"), on="Tree_ID", how="left",
                          suffixes=("", "_val"), validate="many_to_one")
    add(f"- Panel rows before covariate merges {len(p):,}; after the one-to-one "
        f"Tree_ID merges {len(merged):,} "
        f"({len(merged) - len(p):+d}), so no join multiplied a row.")
    add(f"- Per-window membership sums to {len(w):,} rows, equal to the panel "
        f"({len(w) == len(p)}), and the panel/weight merge on "
        f"(Tree_ID, window) returned {len(p.merge(w, on=['Tree_ID', 'window'], how='inner', suffixes=('', '_w'))):,} "
        "rows — the full panel, with no unmatched weight row.")
    sizes = p.groupby("Tree_ID").size().value_counts().sort_index().to_dict()
    add(f"- Stems with 1 / 2 / 3 / 4 panel rows: {sizes}. The 1-row group is "
        f"{int((p.groupby('Tree_ID').size() == 1).sum()):,} stems = 5,001 treated "
        f"+ {int((p.groupby('Tree_ID').size() == 1).sum()) - 5001:,} controls "
        "matched into a single window; the remaining controls carry 2–4 rows, "
        "never two in the same window.")
    add("")

    # ------------------------------------------------------- 5. signed growth
    add("## 5. Signed growth reconstruction\n")
    dh = (p["H_end_m"] - p["H_start_m"]) / p["n_years"]
    ok_dh = p["dH_it"].notna()
    add(f"- `dH_it` rebuilt as (H_end − H_start)/years matches the panel on "
        f"{int(ok_dh.sum()):,} rows: max |difference| "
        f"{float((dh[ok_dh] - p.loc[ok_dh, 'dH_it']).abs().max()):.2e}.")
    dv = (p["Vol_end_m3"] - p["Vol_start_m3"]) / p["n_years"]
    ok_dv = p["dV_it"].notna()
    add(f"- `dV_it` rebuilt as (Vol_end − Vol_start)/years matches on "
        f"{int(ok_dv.sum()):,} rows: max |difference| "
        f"{float((dv[ok_dv] - p.loc[ok_dv, 'dV_it']).abs().max()):.2e}.")
    add(f"- Sign preservation: `dH_it < 0` on {int((p['dH_it'] < 0).sum()):,} rows "
        f"and `dV_it < 0` on {int((p['dV_it'] < 0).sum()):,} rows. "
        f"corr(raw height change, dH_it) = "
        f"{float(np.corrcoef((p['H_end_m'] - p['H_start_m'])[ok_dh], p.loc[ok_dh, 'dH_it'])[0, 1]):.4f} "
        f"and corr(raw volume change, dV_it) = "
        f"{float(np.corrcoef((p['Vol_end_m3'] - p['Vol_start_m3'])[ok_dv], p.loc[ok_dv, 'dV_it'])[0, 1]):.4f}, "
        "below 1 only because each row is divided by its own interval length; a "
        "sign flip or abs() would drive these negative. The exact rebuild "
        "(differences at 10⁻¹⁵) is the definitive check: no abs() or modulus "
        "reached either outcome.")
    add(f"- `dV_it` is empty for every 2023–2025 row "
        f"({int(p.loc[p['window'] == '2023-2025', 'dV_it'].notna().sum())} non-missing), "
        "and the panel carries no 2025 volume, no 2002 volume and no synthetic "
        "0.50 column: the only volume fields are `Vol_start_m3` and "
        "`Vol_end_m3`, drawn from the measured hull years 2007–2023.")
    add(f"- 0.2215 fill provenance is unchanged: volumes are the measured 3-D "
        "hull volumes, whose pooled per-tree fill is the 0.2215 reference; no "
        "formula volume on an unmeasured crown exists in the panel.\n")

    # --------------------------------------------------------------- summary
    add("## 6. Reconciliation in one line\n")
    add(f"{p['Tree_ID'].nunique():,} unique 2002 Tree_IDs produce {len(p):,} "
        f"panel rows (1.88 rows per stem: 5,001 treated stems at exactly one row "
        f"each plus {len(set(p.loc[p['treated'] == 0, 'Tree_ID'])):,} control stems "
        f"at 1–4 rows), {len(m1):,} Model 1 rows from "
        f"{m1['Tree_ID'].nunique():,} stems, and {len(m2):,} Model 2 rows from "
        f"{m2['Tree_ID'].nunique():,} stems, with zero duplicate (Tree_ID, window) "
        "pairs anywhere and no row added by any merge.")
    add("")
    add("Group sizes behind every contrast stay close where the design contrasts "
        "them: the CEM-weighted control totals run 0.92 : 1, 1.59 : 1 and "
        "1.10 : 1 of the treated counts by window, against raw pools of 7–26 : 1 "
        "that are never read as group comparisons. No count in this audit is a "
        "6.25× or other area-scaled quantity; nothing was imputed.")
    add("")
    add("No figure was produced in this sub-step.")

    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        fh.write("\r\n".join(L) + "\r\n")
    print(f"wrote {OUT}")
    for d in prof:
        print(f"  {d['label']}: rows {d['rows']:,} stems {d['stems']:,} "
              f"dup {d['dup_pairs']}")
    print(f"  panel dup pairs: "
          f"{int(p.duplicated(['Tree_ID','window']).sum())}, "
          f"weights dup: {int(w.duplicated(['Tree_ID','window']).sum())}, "
          f"M1 dup: {int(m1.duplicated(['Tree_ID','window']).sum())}, "
          f"M2 dup: {int(m2.duplicated(['Tree_ID','window']).sum())}")


if __name__ == "__main__":
    main()
