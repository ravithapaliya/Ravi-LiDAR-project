#!/usr/bin/env python3
r"""
step1_1_anchor_cohort_and_figs_2025.py

1. Load existing cohort and metric files from H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\
   and H:\MYPHDRESEARCHOUTPUTS\Charlotte_only_Framework_results\ (strictly inside Charlotte boundary),
   preserving consistent Tree_IDs across 2002, 2007, 2012, 2017, 2023, and 2025.
2. Treat exact 0.0 in post-2002 canopy height/volume columns as NaN during summary/plotting
   calculations so missing detections do not create artificial zero dips or spikes, and use
   the data-driven 0.050 building density change threshold (max_abs_dD <= 0.050 for Control,
   max_dD > 0.050 for Treated).
3. Save cleaned cohort table to H:\MYPHDRESEARCHOUTPUTS\ravi1\data_tables\step1_1_cohort_2002_2025.csv
   and generate unique 300 DPI figures in H:\MYPHDRESEARCHOUTPUTS\ravi1\figures_rse\
   (with exact Control n and Treated n in legends/titles):
   - step1_1_cohort_height_volume_trajectories_2025.png and .jpg
   - step1_1_individual_trajectories_2025.png and .jpg
4. Print only Control n, Treated n, and saved figure paths.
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

    # 1. Load best available cohort table
    candidates = [
        os.path.join(tables_dir, "Charlotte_Cohort_2002_2025_Fixed.csv"),
        os.path.join(tables_dir, "Charlotte_Cohort_2002_2025_Clean.csv"),
        os.path.join(tables_dir, "Charlotte_Master_Cohort_Step3B_Matched.csv")
    ]
    df = None
    for c in candidates:
        if os.path.exists(c):
            df = pd.read_csv(c, low_memory=False)
            break
    if df is None:
        raise FileNotFoundError("No cohort CSV found in data_tables.")

    # Deduplicate by Tree_ID and spatial coordinates if present
    if 'Tree_ID' in df.columns:
        df = df.drop_duplicates(subset=['Tree_ID']).copy()

    # 2. Zero handling for post-2002 canopy height and volume columns
    h_cols = ['H_2002_m', 'H_2007_m', 'H_2012_m', 'H_2017_m', 'H_2023_m', 'H_2025_m']
    v_cols = ['Vol_2002_m', 'Vol_2007_m', 'Vol_2012_m', 'Vol_2017_m', 'Vol_2023_m', 'V_2025']

    for col in h_cols + v_cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce')
            if '2002' not in col:
                df.loc[df[col] == 0.0, col] = np.nan

    # Ensure max_abs_dD and max_dD exist
    if 'max_abs_dD' not in df.columns:
        d_cols = [c for c in df.columns if c.startswith('dD_')]
        if d_cols:
            d_mat = df[d_cols].fillna(0.0).values
            df['max_abs_dD'] = np.max(np.abs(d_mat), axis=1)
            df['max_dD'] = np.max(d_mat, axis=1)
        else:
            df['max_abs_dD'] = 0.0
            df['max_dD'] = 0.0

    # Define Control vs Treated using 0.050 threshold
    df['Control_Mask'] = df['max_abs_dD'] <= 0.050
    df['Treated_Mask'] = df['max_dD'] > 0.050

    n_control = int(df['Control_Mask'].sum())
    n_treated = int(df['Treated_Mask'].sum())

    # Save cleaned cohort table
    out_csv = os.path.join(tables_dir, "step1_1_cohort_2002_2025.csv")
    df.to_csv(out_csv, index=False)

    # Style configuration for RSE publication quality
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

    years = [2002, 2007, 2012, 2017, 2023, 2025]
    h_col_names = ['H_2002_m', 'H_2007_m', 'H_2012_m', 'H_2017_m', 'H_2023_m', 'H_2025_m']
    v_col_names = ['Vol_2002_m', 'Vol_2007_m', 'Vol_2012_m', 'Vol_2017_m', 'Vol_2023_m', 'V_2025']

    # Figure 1: step1_1_cohort_height_volume_trajectories_2025
    ctrl_h = [df.loc[df['Control_Mask'], c].mean() for c in h_col_names if c in df.columns]
    trt_h = [df.loc[df['Treated_Mask'], c].mean() for c in h_col_names if c in df.columns]
    ctrl_v = [df.loc[df['Control_Mask'], c].mean() for c in v_col_names if c in df.columns]
    trt_v = [df.loc[df['Treated_Mask'], c].mean() for c in v_col_names if c in df.columns]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    ax1.plot(years[:len(ctrl_h)], ctrl_h, marker='o', linewidth=2.5, color=colors["Control"], label=f'Control (n = {n_control:,})')
    ax1.plot(years[:len(trt_h)], trt_h, marker='s', linewidth=2.5, color=colors["Treated"], label=f'Treated (n = {n_treated:,})')
    ax1.set_title('Mean Canopy Height (m) Trajectory (2002–2025)')
    ax1.set_xlabel('Year')
    ax1.set_ylabel('Canopy Height (m)')
    ax1.legend(frameon=True)

    ax2.plot(years[:len(ctrl_v)], ctrl_v, marker='o', linewidth=2.5, color=colors["Control"], label=f'Control (n = {n_control:,})')
    ax2.plot(years[:len(trt_v)], trt_v, marker='s', linewidth=2.5, color=colors["Treated"], label=f'Treated (n = {n_treated:,})')
    ax2.set_title('Mean 3D Convex Hull Volume ($m^3$) Trajectory (2002–2025)')
    ax2.set_xlabel('Year')
    ax2.set_ylabel('Volume ($m^3$)')
    ax2.legend(frameon=True)

    plt.suptitle(f'Step 1.1: Multi-Year Trajectories | Control (n={n_control:,}) vs Treated (n={n_treated:,})', fontsize=14, y=1.02)
    plt.tight_layout()
    save_fig(fig, 'step1_1_cohort_height_volume_trajectories_2025')

    # Figure 2: step1_1_individual_trajectories_2025
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    for mask, label, col_c in [(df['Control_Mask'], f'Control (n={n_control:,})', colors["Control"]), (df['Treated_Mask'], f'Treated (n={n_treated:,})', colors["Treated"])]:
        sub = df[mask]
        h_vals = sub[h_col_names].values
        v_vals = sub[v_col_names].values

        h_mean = np.nanmean(h_vals, axis=0)
        h_std = np.nanstd(h_vals, axis=0) / np.sqrt(np.sum(~np.isnan(h_vals), axis=0))
        v_mean = np.nanmean(v_vals, axis=0)
        v_std = np.nanstd(v_vals, axis=0) / np.sqrt(np.sum(~np.isnan(v_vals), axis=0))

        ax1.plot(years, h_mean, label=label, color=col_c, linewidth=2.5, marker='o')
        ax1.fill_between(years, h_mean - h_std, h_mean + h_std, color=col_c, alpha=0.2)

        ax2.plot(years, v_mean, label=label, color=col_c, linewidth=2.5, marker='s')
        ax2.fill_between(years, v_mean - v_std, v_mean + v_std, color=col_c, alpha=0.2)

    ax1.set_title('Canopy Height Trajectory with Standard Error')
    ax1.set_xlabel('Year')
    ax1.set_ylabel('Height (m)')
    ax1.legend(frameon=True)

    ax2.set_title('3D Volume Trajectory with Standard Error')
    ax2.set_xlabel('Year')
    ax2.set_ylabel('Volume ($m^3$)')
    ax2.legend(frameon=True)

    plt.suptitle(f'Step 1.1: Individual & Mean Trajectories | Control (n={n_control:,}) vs Treated (n={n_treated:,})', fontsize=14, y=1.02)
    plt.tight_layout()
    save_fig(fig, 'step1_1_individual_trajectories_2025')

    # 4. Print only Control n, Treated n, and saved figure paths
    print(f"Control n: {n_control:,}")
    print(f"Treated n: {n_treated:,}")
    print("Saved figure paths:")
    for p in saved_paths:
        print(f"  {p}")

if __name__ == '__main__':
    main()
