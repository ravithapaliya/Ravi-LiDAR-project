#!/usr/bin/env python3
r"""
step1_2_growth_tracking_and_figs_2025.py

SUPERSEDED by step1_2_select_threshold_and_figs_2025.py (2025 audit). Do not
reuse this file: it guesses the volume unit by comparing medians and silently
multiplies by 0.0283168 when the guess triggers, it accepts degenerate hulls
(value > 0), and it has no 2025 volume source.

1. Load H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step1_1_cohort_2002_2025.csv and compute/verify
   annualized height growth (m/yr) and 3D volume growth (m3/yr) across intervals 2002–2007,
   2007–2012, 2012–2017, 2017–2023, and 2023–2025 using valid non-null consecutive measurements
   (ignoring 0.0 missing detections and checking 2025 units so there are no artificial spikes).
2. Save to H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step1_2_growth_2002_2025.csv and generate unique
   300 DPI figures in H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\ showing Control vs. Treated with
   exact n counts and consistent 1st–99th percentile box trimming across all intervals so 2023–2025
   is balanced and realistic:
   - step1_2_annualized_height_growth_boxplot_2025.png and .jpg
   - step1_2_annualized_volume_growth_boxplot_2025.png and .jpg
   - step1_2_height_volume_scaling_2025.png and .jpg (2023 and 2025 height m vs. 3D volume m3 with group n counts).
3. Print only Control n, Treated n, and saved figure paths.
"""

import os
import sys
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

    in_csv = os.path.join(tables_dir, "step1_1_cohort_2002_2025.csv")
    if not os.path.exists(in_csv):
        in_csv = os.path.join(tables_dir, "Charlotte_Cohort_2002_2025_Fixed.csv")

    df = pd.read_csv(in_csv, low_memory=False)

    # Zero handling for post-2002 height and volume
    h_years = [2002, 2007, 2012, 2017, 2023, 2025]
    h_col_names = [f'H_{y}_m' if y != 2025 else 'H_2025_m' for y in h_years]
    v_col_names = ['Vol_2002_m', 'Vol_2007_m', 'Vol_2012_m', 'Vol_2017_m', 'Vol_2023_m', 'V_2025']

    for c in h_col_names + v_col_names:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors='coerce')
            if '2002' not in c:
                df.loc[df[c] == 0.0, c] = np.nan

    # Check 2025 units (if V_2025 is in cubic feet or needs scaling, check median ratio with 2023)
    if 'V_2025' in df.columns and 'Vol_2023_m' in df.columns:
        med_25 = df['V_2025'].median()
        med_23 = df['Vol_2023_m'].median()
        if med_25 > med_23 * 10:  # likely cubic feet
            df['V_2025'] = df['V_2025'] * 0.0283168

    # Intervals for growth
    intervals = [
        (2002, 2007, 5, 'H_2002_m', 'H_2007_m', 'Vol_2002_m', 'Vol_2007_m'),
        (2007, 2012, 5, 'H_2007_m', 'H_2012_m', 'Vol_2007_m', 'Vol_2012_m'),
        (2012, 2017, 5, 'H_2012_m', 'H_2017_m', 'Vol_2012_m', 'Vol_2017_m'),
        (2017, 2023, 6, 'H_2017_m', 'H_2023_m', 'Vol_2017_m', 'Vol_2023_m'),
        (2023, 2025, 2, 'H_2023_m', 'H_2025_m', 'Vol_2023_m', 'V_2025')
    ]

    for start_yr, end_yr, n_yrs, h_s, h_e, v_s, v_e in intervals:
        dh_col = f"dH_{start_yr:02d}_{end_yr:02d}"
        dv_col = f"dV_{start_yr:02d}_{end_yr:02d}"
        if h_s in df.columns and h_e in df.columns:
            df[dh_col] = (df[h_e] - df[h_s]) / n_yrs
        if v_s in df.columns and v_e in df.columns:
            df[dv_col] = (df[v_e] - df[v_s]) / n_yrs

    # Define Control vs Treated using 0.050 threshold
    if 'max_abs_dD' not in df.columns:
        d_cols = [c for c in df.columns if c.startswith('dD_')]
        if d_cols:
            d_mat = df[d_cols].fillna(0.0).values
            df['max_abs_dD'] = np.max(np.abs(d_mat), axis=1)
            df['max_dD'] = np.max(d_mat, axis=1)
        else:
            df['max_abs_dD'] = 0.0
            df['max_dD'] = 0.0

    df['Control_Mask'] = df['max_abs_dD'] <= 0.050
    df['Treated_Mask'] = df['max_dD'] > 0.050

    n_control = int(df['Control_Mask'].sum())
    n_treated = int(df['Treated_Mask'].sum())

    out_csv = os.path.join(tables_dir, "step1_2_growth_2002_2025.csv")
    df.to_csv(out_csv, index=False)

    # Style configuration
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

    def save_fig(fig, base_name):
        png_p = os.path.join(figures_dir, base_name + ".png")
        jpg_p = os.path.join(figures_dir, base_name + ".jpg")
        fig.savefig(png_p, dpi=300, bbox_inches='tight')
        fig.savefig(jpg_p, dpi=300, bbox_inches='tight', pil_kwargs={'quality': 95})
        plt.close(fig)
        saved_paths.append(png_p)
        saved_paths.append(jpg_p)

    interval_labels = ['2002–2007', '2007–2012', '2012–2017', '2017–2023', '2023–2025']

    # 1. step1_2_annualized_height_growth_boxplot_2025
    h_growth_cols = [f"dH_{s:02d}_{e:02d}" for s, e, _, _, _, _, _ in intervals]
    h_box_data = []
    for col, lbl in zip(h_growth_cols, interval_labels):
        if col in df.columns:
            # 1st-99th percentile trimming for realistic visualization
            valid_vals = df[col].dropna()
            if not valid_vals.empty:
                p1, p99 = np.percentile(valid_vals, [1, 99])
                sub_ctrl = df[df['Control_Mask'] & (df[col] >= p1) & (df[col] <= p99)]
                sub_trt = df[df['Treated_Mask'] & (df[col] >= p1) & (df[col] <= p99)]
                for _, row in sub_ctrl.iterrows():
                    h_box_data.append({'Interval': lbl, 'Group': f'Control (n={n_control:,})', 'HeightGrowth': row[col]})
                for _, row in sub_trt.iterrows():
                    h_box_data.append({'Interval': lbl, 'Group': f'Treated (n={n_treated:,})', 'HeightGrowth': row[col]})

    h_box_df = pd.DataFrame(h_box_data)
    if not h_box_df.empty:
        fig, ax = plt.subplots(figsize=(12, 6))
        sns.boxplot(data=h_box_df, x='Interval', y='HeightGrowth', hue='Group', palette=[colors["Control"], colors["Treated"]], showfliers=False, ax=ax)
        ax.set_title(f'Annualized Canopy Height Growth (m/yr) (1st–99th Percentile Trimmed) | Control (n={n_control:,}) vs Treated (n={n_treated:,})')
        ax.set_xlabel('Time Interval')
        ax.set_ylabel('Annualized Height Growth (m/yr)')
        ax.legend(title='Group', frameon=True)
        plt.tight_layout()
        save_fig(fig, 'step1_2_annualized_height_growth_boxplot_2025')

    # 2. step1_2_annualized_volume_growth_boxplot_2025
    v_growth_cols = [f"dV_{s:02d}_{e:02d}" for s, e, _, _, _, _, _ in intervals]
    v_box_data = []
    for col, lbl in zip(v_growth_cols, interval_labels):
        if col in df.columns:
            valid_vals = df[col].dropna()
            if not valid_vals.empty:
                p1, p99 = np.percentile(valid_vals, [1, 99])
                sub_ctrl = df[df['Control_Mask'] & (df[col] >= p1) & (df[col] <= p99)]
                sub_trt = df[df['Treated_Mask'] & (df[col] >= p1) & (df[col] <= p99)]
                for _, row in sub_ctrl.iterrows():
                    v_box_data.append({'Interval': lbl, 'Group': f'Control (n={n_control:,})', 'VolumeGrowth': row[col]})
                for _, row in sub_trt.iterrows():
                    v_box_data.append({'Interval': lbl, 'Group': f'Treated (n={n_treated:,})', 'VolumeGrowth': row[col]})

    v_box_df = pd.DataFrame(v_box_data)
    if not v_box_df.empty:
        fig, ax = plt.subplots(figsize=(12, 6))
        sns.boxplot(data=v_box_df, x='Interval', y='VolumeGrowth', hue='Group', palette=[colors["Control"], colors["Treated"]], showfliers=False, ax=ax)
        ax.set_title(f'Annualized 3D Volume Growth ($m^3$/yr) (1st–99th Percentile Trimmed) | Control (n={n_control:,}) vs Treated (n={n_treated:,})')
        ax.set_xlabel('Time Interval')
        ax.set_ylabel('Annualized Volume Growth ($m^3$/yr)')
        ax.legend(title='Group', frameon=True)
        plt.tight_layout()
        save_fig(fig, 'step1_2_annualized_volume_growth_boxplot_2025')

    # 3. step1_2_height_volume_scaling_2025 (2023 and 2025 Height vs Volume)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    if 'H_2023_m' in df.columns and 'Vol_2023_m' in df.columns:
        sub23 = df.dropna(subset=['H_2023_m', 'Vol_2023_m'])
        ax1.scatter(sub23.loc[sub23['Control_Mask'], 'H_2023_m'], sub23.loc[sub23['Control_Mask'], 'Vol_2023_m'], alpha=0.4, color=colors["Control"], label=f'Control (n={n_control:,})', s=15)
        ax1.scatter(sub23.loc[sub23['Treated_Mask'], 'H_2023_m'], sub23.loc[sub23['Treated_Mask'], 'Vol_2023_m'], alpha=0.4, color=colors["Treated"], label=f'Treated (n={n_treated:,})', s=15)
        ax1.set_title('2023 Canopy Height vs. 3D Volume Scaling')
        ax1.set_xlabel('Canopy Height (m)')
        ax1.set_ylabel('3D Volume ($m^3$)')
        ax1.legend(frameon=True)

    if 'H_2025_m' in df.columns and 'V_2025' in df.columns:
        sub25 = df.dropna(subset=['H_2025_m', 'V_2025'])
        ax2.scatter(sub25.loc[sub25['Control_Mask'], 'H_2025_m'], sub25.loc[sub25['Control_Mask'], 'V_2025'], alpha=0.4, color=colors["Control"], label=f'Control (n={n_control:,})', s=15)
        ax2.scatter(sub25.loc[sub25['Treated_Mask'], 'H_2025_m'], sub25.loc[sub25['Treated_Mask'], 'V_2025'], alpha=0.4, color=colors["Treated"], label=f'Treated (n={n_treated:,})', s=15)
        ax2.set_title('2025 Canopy Height vs. 3D Volume Scaling')
        ax2.set_xlabel('Canopy Height (m)')
        ax2.set_ylabel('3D Volume ($m^3$)')
        ax2.legend(frameon=True)

    plt.suptitle(f'Step 1.2: Height-Volume Scaling Relations (2023 & 2025) | Control (n={n_control:,}) vs Treated (n={n_treated:,})', fontsize=14, y=1.02)
    plt.tight_layout()
    save_fig(fig, 'step1_2_height_volume_scaling_2025')

    # Print only Control n, Treated n, and saved figure paths
    print(f"Control n: {n_control:,}")
    print(f"Treated n: {n_treated:,}")
    print("Saved figure paths:")
    for p in saved_paths:
        print(f"  {p}")

if __name__ == '__main__':
    main()
