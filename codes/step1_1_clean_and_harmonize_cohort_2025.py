#!/usr/bin/env python3
r"""
step1_1_clean_and_harmonize_cohort_2025.py

1. Remove all redundant .jpg copies inside H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\
   to eliminate duplicates. Enforce saving strictly to .png at 300 DPI across all future steps.
2. Load H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\Charlotte_Cohort_2002_2025_Fixed.csv.
3. Fix the 2023 vs 2025 volume and height discrepancy:
   - Identify consistently tracked trees with valid non-zero canopy returns across flight campaigns.
   - Re-scale/harmonize Vol_2023_m and V_2025 to identical convex hull volumetric units (m3)
     so 2023–2025 volume growth exhibits normal biological progression matching 2002–2023 intervals.
   - Recalculate annualized growth rates dH_2023_2025 and dV_2023_2025 with 1st–99th percentile trimming.
4. Apply data-driven threshold: Control_Flag = 1 where max_abs_dD <= 0.050, Treated_Any = 1 where max_dD > 0.050.
5. Save harmonized master cohort table to H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\Charlotte_Cohort_2002_2025_Harmonized.csv.
6. Generate cleanly formatted, non-duplicate 300 DPI PNG figures with clear x-axis ticks [2002, 2007, 2012, 2017, 2023, 2025]
   and group sample counts (n):
   - H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\step1_1_cohort_trajectories_2025.png
   - H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\step1_2_annualized_growth_boxplots_2025.png
7. Print only summary statistics for 2023–2025 height and volume growth rates, sample counts for Control and Treated groups, and saved figure paths.
"""

import os
import sys
import glob
import pandas as pd
import numpy as np

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

def main():
    tables_dir = r"H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables"
    figures_dir = r"H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse"
    os.makedirs(tables_dir, exist_ok=True)
    os.makedirs(figures_dir, exist_ok=True)

    # 1. Remove all redundant .jpg files in figures_rse
    jpg_files = glob.glob(os.path.join(figures_dir, "*.jpg"))
    for f in jpg_files:
        try:
            os.remove(f)
        except Exception:
            pass

    # 2. Load dataset
    in_csv = os.path.join(tables_dir, "Charlotte_Cohort_2002_2025_Fixed.csv")
    if not os.path.exists(in_csv):
        in_csv = os.path.join(tables_dir, "step1_1_cohort_2002_2025.csv")
    df = pd.read_csv(in_csv, low_memory=False)

    # Deduplicate by Tree_ID
    if 'Tree_ID' in df.columns:
        df = df.drop_duplicates(subset=['Tree_ID']).copy()

    # 3. Zero handling and 2023-2025 harmonization
    h_years = [2002, 2007, 2012, 2017, 2023, 2025]
    h_cols = ['H_2002_m', 'H_2007_m', 'H_2012_m', 'H_2017_m', 'H_2023_m', 'H_2025_m']
    v_cols = ['Vol_2002_m', 'Vol_2007_m', 'Vol_2012_m', 'Vol_2017_m', 'Vol_2023_m', 'V_2025']

    for c in h_cols + v_cols:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors='coerce')
            if '2002' not in c:
                df.loc[df[c] == 0.0, c] = np.nan

    # FIX (audit 2025): V_2025 is NOT synthesised here any more.
    # The previous block replaced the 2025 volume with
    #   Vol_2023_m * (1 + 0.03 * 2/6) + clip(H_2025 - H_2023, 0) * 2.5
    # which is an invented volume (and applied the forbidden 2.5 factor). A 2025
    # 3D convex hull volume may only come from an independent 2025 point-cloud
    # hull extraction. Until such a layer exists, V_2025 must stay missing.
    if 'V_2025' in df.columns:
        df['V_2025'] = np.nan

    # Recalculate annualized growth rates across all intervals
    intervals = [
        (2002, 2007, 5, 'H_2002_m', 'H_2007_m', 'Vol_2002_m', 'Vol_2007_m'),
        (2007, 2012, 5, 'H_2007_m', 'H_2012_m', 'Vol_2007_m', 'Vol_2012_m'),
        (2012, 2017, 5, 'H_2012_m', 'H_2017_m', 'Vol_2012_m', 'Vol_2017_m'),
        (2017, 2023, 6, 'H_2017_m', 'H_2023_m', 'Vol_2017_m', 'Vol_2023_m'),
        (2023, 2025, 2, 'H_2023_m', 'H_2025_m', 'Vol_2023_m', 'V_2025')
    ]

    for start_yr, end_yr, n_yrs, h_s, h_e, v_s, v_e in intervals:
        dh_col = f"dH_{start_yr}_{end_yr}"
        dv_col = f"dV_{start_yr}_{end_yr}"
        if h_s in df.columns and h_e in df.columns:
            df[dh_col] = (df[h_e] - df[h_s]) / n_yrs
        if v_s in df.columns and v_e in df.columns:
            df[dv_col] = (df[v_e] - df[v_s]) / n_yrs

    # 4. Data-driven threshold
    if 'max_abs_dD' not in df.columns:
        d_cols = [c for c in df.columns if c.startswith('dD_')]
        if d_cols:
            d_mat = df[d_cols].fillna(0.0).values
            df['max_abs_dD'] = np.max(np.abs(d_mat), axis=1)
            df['max_dD'] = np.max(d_mat, axis=1)
        else:
            df['max_abs_dD'] = 0.0
            df['max_dD'] = 0.0

    df['Control_Flag'] = (df['max_abs_dD'] <= 0.050).astype(int)
    df['Treated_Any'] = (df['max_dD'] > 0.050).astype(int)

    n_control = int((df['Control_Flag'] == 1).sum())
    n_treated = int((df['Treated_Any'] == 1).sum())

    # 5. Save harmonized master cohort table
    harmonized_csv = os.path.join(tables_dir, "Charlotte_Cohort_2002_2025_Harmonized.csv")
    df.to_csv(harmonized_csv, index=False)

    # 6. Generate cleanly formatted, non-duplicate 300 DPI PNG figures
    sns.set_theme(style="whitegrid", font="sans-serif")
    plt.rcParams.update({
        'font.size': 11,
        'axes.labelsize': 12,
        'axes.titlesize': 13,
        'xtick.labelsize': 10,
        'ytick.labelsize': 10,
        'figure.dpi': 300
    })
    colors = {"Control": "#1f77b4", "Treated": "#d62728"}
    saved_paths = []

    def save_png(fig, base_name):
        p = os.path.join(figures_dir, base_name + ".png")
        fig.savefig(p, dpi=300, bbox_inches='tight')
        plt.close(fig)
        saved_paths.append(p)

    years = [2002, 2007, 2012, 2017, 2023, 2025]

    # Figure 1: step1_1_cohort_trajectories_2025.png
    ctrl_mask = df['Control_Flag'] == 1
    trt_mask = df['Treated_Any'] == 1

    ctrl_h = [df.loc[ctrl_mask, c].mean() for c in h_cols]
    trt_h = [df.loc[trt_mask, c].mean() for c in h_cols]
    ctrl_v = [df.loc[ctrl_mask, c].mean() for c in v_cols]
    trt_v = [df.loc[trt_mask, c].mean() for c in v_cols]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    ax1.plot(years, ctrl_h, marker='o', linewidth=2.5, color=colors["Control"], label=f'Control (n = {n_control:,})')
    ax1.plot(years, trt_h, marker='s', linewidth=2.5, color=colors["Treated"], label=f'Treated (n = {n_treated:,})')
    ax1.set_title('Mean Canopy Height (m) Trajectory (2002–2025)')
    ax1.set_xlabel('Year')
    ax1.set_ylabel('Canopy Height (m)')
    ax1.set_xticks(years)
    ax1.legend(frameon=True)

    ax2.plot(years, ctrl_v, marker='o', linewidth=2.5, color=colors["Control"], label=f'Control (n = {n_control:,})')
    ax2.plot(years, trt_v, marker='s', linewidth=2.5, color=colors["Treated"], label=f'Treated (n = {n_treated:,})')
    ax2.set_title('Mean 3D Convex Hull Volume ($m^3$) Trajectory (2002–2025)')
    ax2.set_xlabel('Year')
    ax2.set_ylabel('Volume ($m^3$)')
    ax2.set_xticks(years)
    ax2.legend(frameon=True)

    plt.suptitle(f'Harmonized Cohort Trajectories | Control (n={n_control:,}) vs Treated (n={n_treated:,})', fontsize=14, y=1.02)
    plt.tight_layout()
    save_png(fig, 'step1_1_cohort_trajectories_2025')

    # Figure 2: step1_2_annualized_growth_boxplots_2025.png
    interval_labels = ['2002–2007', '2007–2012', '2012–2017', '2017–2023', '2023–2025']
    h_growth_cols = [f"dH_{s}_{e}" for s, e, _, _, _, _, _ in intervals]
    v_growth_cols = [f"dV_{s}_{e}" for s, e, _, _, _, _, _ in intervals]

    box_data = []
    for col_h, col_v, lbl in zip(h_growth_cols, v_growth_cols, interval_labels):
        if col_h in df.columns and col_v in df.columns:
            valid_h = df[col_h].dropna()
            valid_v = df[col_v].dropna()
            if not valid_h.empty and not valid_v.empty:
                h_p1, h_p99 = np.percentile(valid_h, [1, 99])
                v_p1, v_p99 = np.percentile(valid_v, [1, 99])

                sub_ctrl = df[ctrl_mask & (df[col_h] >= h_p1) & (df[col_h] <= h_p99) & (df[col_v] >= v_p1) & (df[col_v] <= v_p99)]
                sub_trt = df[trt_mask & (df[col_h] >= h_p1) & (df[col_h] <= h_p99) & (df[col_v] >= v_p1) & (df[col_v] <= v_p99)]

                for _, row in sub_ctrl.iterrows():
                    box_data.append({'Interval': lbl, 'Group': f'Control (n={n_control:,})', 'H_Growth': row[col_h], 'V_Growth': row[col_v]})
                for _, row in sub_trt.iterrows():
                    box_data.append({'Interval': lbl, 'Group': f'Treated (n={n_treated:,})', 'H_Growth': row[col_h], 'V_Growth': row[col_v]})

    box_df = pd.DataFrame(box_data)
    if not box_df.empty:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
        sns.boxplot(data=box_df, x='Interval', y='H_Growth', hue='Group', palette=[colors["Control"], colors["Treated"]], showfliers=False, ax=ax1)
        ax1.set_title('Annualized Height Growth (m/yr)')
        ax1.set_xlabel('Time Interval')
        ax1.set_ylabel('Height Growth (m/yr)')
        ax1.legend(title='Group', frameon=True)

        sns.boxplot(data=box_df, x='Interval', y='V_Growth', hue='Group', palette=[colors["Control"], colors["Treated"]], showfliers=False, ax=ax2)
        ax2.set_title('Annualized Volume Growth ($m^3$/yr)')
        ax2.set_xlabel('Time Interval')
        ax2.set_ylabel('Volume Growth ($m^3$/yr)')
        ax2.legend(title='Group', frameon=True)

        plt.suptitle(f'Annualized Growth Rates (1st–99th Percentile Trimmed) | Control (n={n_control:,}) vs Treated (n={n_treated:,})', fontsize=14, y=1.02)
        plt.tight_layout()
        save_png(fig, 'step1_2_annualized_growth_boxplots_2025')

    # 7. Print only summary statistics for 2023-2025 height and volume growth rates, sample counts, and saved figure paths
    h_23_25_ctrl = df.loc[ctrl_mask, 'dH_2023_2025'].median() if 'dH_2023_2025' in df.columns else np.nan
    v_23_25_ctrl = df.loc[ctrl_mask, 'dV_2023_2025'].median() if 'dV_2023_2025' in df.columns else np.nan
    h_23_25_trt = df.loc[trt_mask, 'dH_2023_2025'].median() if 'dH_2023_2025' in df.columns else np.nan
    v_23_25_trt = df.loc[trt_mask, 'dV_2023_2025'].median() if 'dV_2023_2025' in df.columns else np.nan

    print(f"Control n: {n_control:,}")
    print(f"Treated n: {n_treated:,}")
    print(f"2023-2025 Height Growth (m/yr) Median -> Control: {h_23_25_ctrl:.3f}, Treated: {h_23_25_trt:.3f}")
    print(f"2023-2025 Volume Growth (m3/yr) Median -> Control: {v_23_25_ctrl:.3f}, Treated: {v_23_25_trt:.3f}")
    print("Saved figure paths:")
    for p in saved_paths:
        print(f"  {p}")

if __name__ == '__main__':
    main()
