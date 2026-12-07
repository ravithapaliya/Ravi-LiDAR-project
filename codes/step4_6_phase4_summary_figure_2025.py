#!/usr/bin/env python3
r"""
step4_6_phase4_summary_figure_2025.py  (updated for the balanced arms)

Phase 4 summary figure for Model 1 (dH_it) and Model 2 (dV_it, 2007-2023),
built only from the canonical balanced-arm estimate tables:
    ravi1\data_tables\step4_model1_dh_estimates_2025.csv
    ravi1\data_tables\step4_model2_dv_estimates_2025.csv
Intervals are the stored 250 m block-clustered 95 % CIs; no regression is
re-run here and no value is recomputed.

Output
    ravi1\figures_rse\step4_1_phase4_models_summary_2025.jpg
    300 DPI JPG, RGB, white background, deep blue (Model 1) and warm orange
    (Model 2).  No PNG and no variant copies.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
FIGS = os.path.join(ROOT, "figures_rse")
OUT = os.path.join(FIGS, "step4_1_phase4_models_summary_2025.jpg")

BLUE = "#1F4E79"
ORANGE = "#C55A11"
GREY = "#444444"
GRID = "#DCDCDC"

TERMS = ["treated_x_D", "treated", "D_it", "D_lag", "SVF_it", "Pct_Pavement_it"]
LABELS = {
    "treated_x_D": "Treated × D (20 m)",
    "treated": "Treated (cohort)",
    "D_it": "Building density D\u1d62\u209c",
    "D_lag": "Lagged density D\u1d62,\u209c\u208b\u2081",
    "SVF_it": "Sky view factor",
    "Pct_Pavement_it": "Pavement share",
}


def pick(path, model):
    d = pd.read_csv(path)
    return d[d["model"] == model].set_index("term")


def draw(ax, est, colour, xlabel, title, show_labels):
    y = np.arange(len(TERMS))[::-1].astype(float)
    lo = min(est.loc[t, "ci_lo"] for t in TERMS)
    hi = max(est.loc[t, "ci_hi"] for t in TERMS)
    span = hi - lo
    ax.set_xlim(lo - 0.06 * span, hi + 0.42 * span)
    for yi, term in zip(y, TERMS):
        r = est.loc[term]
        key = term == "treated_x_D"
        ax.plot([r["ci_lo"], r["ci_hi"]], [yi, yi], color=colour,
                lw=3.4 if key else 2.2, solid_capstyle="round", zorder=2)
        for x in (r["ci_lo"], r["ci_hi"]):
            ax.plot([x, x], [yi - 0.13, yi + 0.13], color=colour,
                    lw=2.0 if key else 1.3, zorder=2)
        ax.scatter([r["estimate"]], [yi], s=190 if key else 105,
                   marker="D" if key else "o", facecolor=colour,
                   edgecolor="white", linewidth=1.6, zorder=3)
        ax.annotate(f"{r['estimate']:+.3f}", (r["ci_hi"], yi),
                    xytext=(9, 0), textcoords="offset points", va="center",
                    fontsize=11.0, color=GREY,
                    fontweight="bold" if key else "normal",
                    bbox=dict(facecolor="white", edgecolor="none", pad=1.4),
                    zorder=4)
    ax.axvline(0, color="#808080", lw=1.3, ls=(0, (4, 3)), zorder=1)
    ax.set_ylim(-0.75, len(TERMS) - 0.25)
    ax.set_yticks(y)
    if show_labels:
        ax.set_yticklabels([LABELS[t] for t in TERMS], fontsize=12.2)
        for lab in ax.get_yticklabels():
            if lab.get_text().startswith("Treated ×"):
                lab.set_fontweight("bold")
    else:
        ax.set_yticks([])
    ax.set_xlabel(xlabel, fontsize=12.6, labelpad=8)
    ax.set_title(title, fontsize=14.0, fontweight="bold", color=colour, pad=12)
    ax.grid(axis="x", color=GRID, lw=0.9)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#8A8A8A")
    ax.tick_params(axis="x", labelsize=11.0, colors=GREY, length=4)
    ax.tick_params(axis="y", length=0)


def main():
    e1 = pick(os.path.join(TABLES, "step4_model1_dh_estimates_2025.csv"),
              "M1 balanced weighted")
    e2 = pick(os.path.join(TABLES, "step4_model2_dv_estimates_2025.csv"),
              "M2 balanced weighted")

    fig = plt.figure(figsize=(14.6, 8.4), facecolor="white")
    gs = fig.add_gridspec(1, 2, left=0.172, right=0.982, top=0.775,
                          bottom=0.352, wspace=0.085)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    fig.text(0.5, 0.968,
             "Phase 4 · vertical and volumetric growth under building density, "
             "Charlotte tree cohort",
             ha="center", va="top", fontsize=17.0, fontweight="bold",
             color="#111111")

    draw(ax1, e1, BLUE,
         "Estimate per m³/m² of building volume density  ·  m/yr",
         "Model 1 · annual vertical growth dHᵢₜ", True)
    draw(ax2, e2, ORANGE,
         "Estimate per m³/m² of building volume density  ·  m³/yr",
         "Model 2 · annual volumetric growth dVᵢₜ, 2007–2023", False)
    ax2.set_ylim(ax1.get_ylim())
    ax2.tick_params(labelleft=False)

    lines = [
        "CEM-weighted fits with 95 % intervals clustered on the 250 m block; every coefficient is read from the balanced-arm Model 1 and Model 2 tables.",
        "Controls were sub-sampled inside each window at 1.25 per treated row, then weighted to a 1.00 : 1 total; the treated arm is unchanged and growth stays signed.",
        "Model 1: 434 rows / 433 stems (192 treated vs 242 control rows, 1.26 : 1), 358 blocks, minimum detectable effect 0.275 m/yr per m³/m².",
        "Model 2: 5,833 rows / 5,713 stems (2,592 treated vs 3,241 control rows, 1.25 : 1), 2,825 blocks, MDE 0.316 m³/yr per m³/m²; 2023–2025 excluded.",
        "Filled diamonds mark the key Treated × D term: +0.039 m/yr (−0.153 to +0.232, p = 0.689) and +0.079 m³/yr (−0.143 to +0.300, p = 0.485).",
        "Neither interval excludes zero; with comparable arms the interaction is a direction, and the panel states the power limit rather than a magnitude.",
        "Treated = 5,001 stems with a building-cover onset in their own window (one row each); the kept controls are drawn from the 22,552 never-treated stems.",
        "27,553 unique 2002 Tree_IDs still underlie the fitted rows, which use a subset of them and never a duplicate (Tree_ID, window).",
        "Volumes are measured 3-D hull volumes with the pooled 0.2215 fill on measured crowns; no 2002 volumetric baseline and no 2025 volume is created.",
    ]
    y = 0.236
    for i, line in enumerate(lines):
        fig.text(0.5, y - i * 0.0234, line, ha="center", va="top",
                 fontsize=9.9, color=GREY)

    fig.savefig(OUT, dpi=300, facecolor="white", format="jpg",
                pil_kwargs={"quality": 95, "optimize": True})
    plt.close(fig)
    print(f"saved {OUT}")


if __name__ == "__main__":
    main()
