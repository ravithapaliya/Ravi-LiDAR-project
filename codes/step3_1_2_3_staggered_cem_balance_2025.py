#!/usr/bin/env python3
r"""
Phase 3 -- staggered cohorts, CEM matching and weighted covariate balance.

Step 3.1  staggered treatment cohorts
    Treatment is the appearance of new building footprint inside the 20 m
    root-zone buffer, read from the per-year building-cover series already
    carried by the Phase 1.3 stressor table (bldg_cover_<year>, footprint share
    of a 20 m circle).  Four interval windows are allowed, matching the LiDAR
    flights: 2007-2012, 2012-2017, 2017-2023, 2023-2025.  A tree is a treatment
    tree in the first window that satisfies all of:
        d_cover >= 0.02                      (2 % of the buffer, ~25 m2)
        d_cover / cover_start >= 0.25        when cover_start >= 0.05,
        cover_end >= 0.10                    when cover_start < 0.05
        cover_2025 >= cover_start + 0.5*d     (the gain persists to 2025)
    Never-treated controls are trees with no qualifying window and a total
    |cover_2025 - cover_2002| < 0.02 (static surroundings).  Trees that moved
    without reaching the spike rule are kept as 'changed_no_spike' and are used
    neither as treated nor as controls, and trees with a missing cover year are
    'unknown' rather than static.

Step 3.2  coarsened exact matching, per staggered cohort
    Baseline covariates are read at the start year of each cohort:
        initial height (earliest measured height up to the start year),
        initial 3D crown volume (earliest measured volume up to the start year),
        baseline 20 m building cover, baseline SVF, baseline pavement share,
        LCZ class, functional group.
    Height is binned at 1.0 m and volume in quintiles; if treated retention
    falls below RETAIN_MIN the bins are widened (height 1.5 m, then 2.0 m;
    volume quartiles, then terciles) and the choice is logged.  Controls are
    weighted n_treated / n_control inside each exact stratum; strata without
    both sides contribute nothing.  A control used by several cohorts keeps one
    row and its weights are summed, so Tree_IDs stay unique.

Step 3.3  weighted balance
    Standardized mean differences, unweighted before matching and
    CEM-weighted after matching, for every baseline covariate.

No NPA is used anywhere.  Units: EPSG:2264, US survey feet; heights and volumes
are metres and cubic metres.
"""

import os
import argparse

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = r"H:\MYPHDRESEARCHOUTPUTS\ravi1"
TABLES = os.path.join(ROOT, "data_tables")
FIGS = os.path.join(ROOT, "figures_rse")

STEP22 = os.path.join(TABLES, "step2_2_validated_cohort_2025.csv")
STEP13 = os.path.join(TABLES, "step1_3_full_buffer_stressors_2002_2025.csv")

OUT_31 = os.path.join(TABLES, "step3_1_staggered_cohorts_2025.csv")
OUT_32 = os.path.join(TABLES, "step3_2_cem_matched_2025.csv")
OUT_33 = os.path.join(TABLES, "step3_3_cem_balance_2025.csv")
FIG_LOVE = os.path.join(FIGS, "step3_3_cem_love_plot_weighted_2025.jpg")

YEARS = [2002, 2007, 2012, 2017, 2023, 2025]
VOL_YEARS = [2007, 2012, 2017, 2023]
INTERVALS = [(2007, 2012), (2012, 2017), (2017, 2023), (2023, 2025)]

D_COVER_MIN = 0.02
REL_GAIN_MIN = 0.25
ABS_END_MIN = 0.10
STATIC_MAX = 0.02
RETAIN_MIN = 0.70
SITE_BINS = 4

COVARS = [
    ("H_base_m", "Initial height"),
    ("V_base_m3", "Initial crown volume"),
    ("bldg_base", "Baseline building cover (20 m)"),
    ("svf_base", "Baseline sky view factor"),
    ("pave_base", "Baseline pavement share"),
    ("LCZ", "LCZ class"),
    ("func_group", "Functional group"),
]

OI_BLUE = "#0072B2"
OI_VERM = "#D55E00"
OI_GREEN = "#009E73"
OI_GREY = "#555555"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 300,
})


def log(msg):
    print(msg, flush=True)


def save(fig, path):
    fig.savefig(path, dpi=300, format="jpg", bbox_inches="tight",
                facecolor="white", pil_kwargs={"quality": 95})
    plt.close(fig)
    log(f"saved {path}")


def clean_axes(ax):
    ax.grid(axis="x", color="#E9E9E9", linewidth=0.55)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


# ----------------------------------------------------------------------
# uniqueness
# ----------------------------------------------------------------------
def check_unique(df, stage):
    n = len(df)
    uniq = df["Tree_ID"].nunique()
    log(f"  uniqueness [{stage}]: {n:,} rows, {uniq:,} unique Tree_IDs, "
        f"{n - uniq:,} duplicate IDs")
    if n != uniq:
        raise RuntimeError(f"duplicate Tree_ID at stage '{stage}'")
    if {"X_Coord", "Y_Coord"}.issubset(df.columns):
        from scipy.spatial import cKDTree
        xy = np.column_stack([df["X_Coord"].to_numpy(), df["Y_Coord"].to_numpy()])
        pairs = cKDTree(xy).query_pairs(0.5, output_type="ndarray")
        log(f"    coordinate pairs <= 0.5 ft: {len(pairs):,}")
        if len(pairs):
            raise RuntimeError(f"coincident crowns at stage '{stage}'")
    return True


# ----------------------------------------------------------------------
# Step 3.1
# ----------------------------------------------------------------------
def load_phase2():
    d = pd.read_csv(STEP22, low_memory=False)
    cols = ["Tree_ID"] + [f"{c}_{y}" for c in ("bldg_cover", "SVF", "pct_pavement")
                          for y in YEARS]
    s = pd.read_csv(STEP13, usecols=cols, low_memory=False)
    df = d.merge(s, on="Tree_ID", how="left", validate="one_to_one")
    if len(df) != len(d):
        raise RuntimeError("stressor join changed the row count")
    df = df.sort_values("Tree_ID").reset_index(drop=True)
    check_unique(df, "phase 2 cohort + stressors")
    return df


def build_cohorts(df):
    cover = {y: pd.to_numeric(df[f"bldg_cover_{y}"], errors="coerce").to_numpy()
             for y in YEARS}
    valid = np.ones(len(df), dtype=bool)
    for y in YEARS:
        valid &= np.isfinite(cover[y])
    log(f"  trees with a complete building-cover series: {int(valid.sum()):,} "
        f"of {len(df):,}")

    spikes = {}
    for a, b in INTERVALS:
        dlt = cover[b] - cover[a]
        with np.errstate(invalid="ignore", divide="ignore"):
            rel = np.where(cover[a] >= 0.05, dlt / np.maximum(cover[a], 1e-9), np.nan)
        mag = np.where(cover[a] >= 0.05, rel >= REL_GAIN_MIN, cover[b] >= ABS_END_MIN)
        persist = cover[2025] >= cover[a] + 0.5 * dlt
        m = (dlt >= D_COVER_MIN) & mag & persist & valid
        spikes[(a, b)] = m
        log(f"  spike {a}-{b}: {int(m.sum()):,} trees "
            f"(d_cover >= {D_COVER_MIN:.2f}, gain rule, persists to 2025)")

    first = np.array([""] * len(df), dtype=object)
    for a, b in INTERVALS:
        key = f"{a}-{b}"
        first = np.where((first == "") & spikes[(a, b)], key, first)

    total_change = np.abs(cover[2025] - cover[2002])
    static = total_change < STATIC_MAX

    label = np.where(first != "", first, np.where(~valid, "unknown",
                     np.where(static, "never_treated", "changed_no_spike")))
    df = df.copy()
    df["cohort"] = label
    df["first_treat_interval"] = first
    df["cover_change_2002_2025"] = total_change
    df["n_spike_intervals"] = np.sum(list(spikes.values()), axis=0)

    for a, b in INTERVALS:
        df[f"d_cover_{a}_{b}"] = cover[b] - cover[a]

    vc = df["cohort"].value_counts()
    log("  cohort assignment:")
    for k in ["2007-2012", "2012-2017", "2017-2023", "2023-2025",
              "never_treated", "changed_no_spike", "unknown"]:
        if k in vc.index:
            log(f"    {k:<16} {int(vc[k]):>6,}")
    log(f"    no tree carries more than one cohort label: "
        f"{int((df.groupby('Tree_ID').size() > 1).sum())} duplicated IDs")
    return df


def add_baseline(df):
    """Baseline covariates at the start year of each tree's cohort."""
    out = df.copy()
    out["baseline_year"] = out["cohort"].map(
        {f"{a}-{b}": a for a, b in INTERVALS}).astype("float")

    h = np.full(len(out), np.nan)
    v = np.full(len(out), np.nan)
    yrs = out["baseline_year"].to_numpy()
    for y in YEARS:
        col = pd.to_numeric(out[f"H_{y}_m"], errors="coerce").to_numpy()
        take = np.isfinite(col) & np.isnan(h) & (np.isnan(yrs) | (y <= yrs))
        h[take] = col[take]
        if y >= 2007 and f"Vol_{y}_m" in out.columns:
            vcol = pd.to_numeric(out[f"Vol_{y}_m"], errors="coerce").to_numpy()
            take = np.isfinite(vcol) & np.isnan(v) & (np.isnan(yrs) | (y <= yrs))
            v[take] = vcol[take]
    out["H_base_m"] = h
    out["V_base_m3"] = v
    return out


# ----------------------------------------------------------------------
# Step 3.2  CEM
# ----------------------------------------------------------------------
def baseline_at(df, a):
    """Baseline covariates as observed at the start year a of one cohort.

    Height and volume use the tree's earliest valid measurement up to a, so a
    tree measured first in 2007 keeps a 2007 baseline for every later cohort.
    The site covariates are read at a itself, which is what makes a control
    comparable to the treated trees whose infill starts in that window.
    """
    out = df.copy()
    h = np.full(len(out), np.nan)
    v = np.full(len(out), np.nan)
    for y in [t for t in YEARS if t <= a]:
        col = pd.to_numeric(out[f"H_{y}_m"], errors="coerce").to_numpy()
        take = np.isfinite(col) & np.isnan(h)
        h[take] = col[take]
        if y >= 2007 and f"Vol_{y}_m" in out.columns:
            vcol = pd.to_numeric(out[f"Vol_{y}_m"], errors="coerce").to_numpy()
            take = np.isfinite(vcol) & np.isnan(v)
            v[take] = vcol[take]
    out["H_base_m"] = h
    out["V_base_m3"] = v
    out["bldg_base"] = pd.to_numeric(out[f"bldg_cover_{a}"], errors="coerce")
    out["svf_base"] = pd.to_numeric(out[f"SVF_{a}"], errors="coerce")
    out["pave_base"] = pd.to_numeric(out[f"pct_pavement_{a}"], errors="coerce")
    out["baseline_year"] = a
    return out


def quantile_edges(values, nbins):
    v = pd.to_numeric(pd.Series(values), errors="coerce").to_numpy()
    v = v[np.isfinite(v)]
    if len(v) < nbins + 1:
        return None
    q = np.quantile(v, np.linspace(0, 1, nbins + 1))
    q = np.unique(q)
    return q if len(q) >= 2 else None


def make_strata(t, c, height_w, vol_bins, site_bins=4):
    def cut(part, col, nbins, fixed=None):
        v = pd.to_numeric(part[col], errors="coerce")
        edges = fixed if fixed is not None else quantile_edges(
            pd.concat([t[col], c[col]], ignore_index=True), nbins)
        if edges is None:
            return np.zeros(len(part))
        return pd.cut(v, edges, labels=False, include_lowest=True).to_numpy()

    keys = []
    for part in (t, c):
        hb = np.floor(pd.to_numeric(part["H_base_m"], errors="coerce") / height_w)
        vb = cut(part, "V_base_m3", vol_bins)
        bb = cut(part, "bldg_base", site_bins,
                 fixed=np.array([-1e-9, 1e-9, 0.05, 0.15, 1.01]))
        sv = cut(part, "svf_base", site_bins)
        pv = cut(part, "pave_base", site_bins)
        lz = pd.to_numeric(part["LCZ"], errors="coerce").to_numpy()
        fg = pd.to_numeric(part["func_group"], errors="coerce").to_numpy()
        keys.append(list(zip(hb, vb, bb, sv, pv, lz, fg)))
    return keys[0], keys[1]


def match_once(t, c, height_w, vol_bins, site_bins=4):
    tk, ck = make_strata(t, c, height_w, vol_bins, site_bins)
    t = t.assign(_key=pd.Series(tk, index=t.index).astype(str))
    c = c.assign(_key=pd.Series(ck, index=c.index).astype(str))
    t = t[~t["_key"].str.contains("nan")]
    c = c[~c["_key"].str.contains("nan")]
    nt = t["_key"].value_counts()
    nc = c["_key"].value_counts()
    common = nt.index.intersection(nc.index)
    w_ctrl = (nt[common] / nc[common])
    t_ok = t[t["_key"].isin(common)].copy()
    c_ok = c[c["_key"].isin(common)].copy()
    c_ok["weight"] = c_ok["_key"].map(w_ctrl).astype(float)
    return t_ok, c_ok


def run_cem(df, height_w, vol_bins):
    frames = []
    for a, b in INTERVALS:
        key = f"{a}-{b}"
        keep_ids = set(df.loc[df["cohort"].isin([key, "never_treated"]), "Tree_ID"])
        if not keep_ids:
            continue
        block = baseline_at(df[df["Tree_ID"].isin(keep_ids)], a)
        t = block[block["cohort"] == key].copy()
        c = block[block["cohort"] == "never_treated"].copy()
        if not len(t) or not len(c):
            continue
        t_ok, c_ok = match_once(t, c, height_w, vol_bins, SITE_BINS)
        t_ok["weight"] = 1.0
        t_ok["role"] = "treated"
        c_ok["role"] = "control"
        t_ok["matched_cohort"] = key
        c_ok["matched_cohort"] = key
        frames.append((key, len(t), t_ok, c_ok))
    return frames


def choose_bins(df):
    trials = [(1.0, 5), (1.5, 5), (1.5, 4), (2.0, 4), (2.0, 3)]
    best = None
    log("  bin / quantile trial (treated retained across all cohorts):")
    for hw, vb in trials:
        frames = run_cem(df, hw, vb)
        n_in = sum(f[1] for f in frames)
        n_out = sum(len(f[2]) for f in frames)
        keep = n_out / n_in if n_in else 0.0
        log(f"    height {hw:.1f} m bins, volume {vb} bins: "
            f"{n_out:,} of {n_in:,} treated retained ({100*keep:.1f} %)")
        if best is None or keep > best[0]:
            best = (keep, hw, vb, frames)
        if keep >= RETAIN_MIN:
            return hw, vb, frames, keep
    log(f"    no configuration reached {RETAIN_MIN:.0%}; keeping the best "
        f"({best[1]:.1f} m, {best[2]} bins, {100*best[0]:.1f} %)")
    return best[1], best[2], best[3], float(best[0])


def assemble_matched(frames):
    """One row per Tree_ID: treated plus each control used, weights summed."""
    treated = pd.concat([f[2] for f in frames]).sort_values("Tree_ID")
    ctrl = pd.concat([f[3] for f in frames]).sort_values(
        ["matched_cohort", "Tree_ID"])
    first = ctrl.drop_duplicates("Tree_ID", keep="first").copy()
    sums = ctrl.groupby("Tree_ID")["weight"].sum()
    cnts = ctrl.groupby("Tree_ID")["matched_cohort"].nunique()
    first["weight"] = first["Tree_ID"].map(sums).astype(float)
    first["n_cohorts"] = first["Tree_ID"].map(cnts).astype(int)
    first["role"] = "control"
    out = pd.concat([treated, first], ignore_index=True)
    out = out.sort_values(["role", "Tree_ID"]).reset_index(drop=True)
    return out


def smd(a, b, wa=None, wb=None):
    a = pd.to_numeric(pd.Series(a), errors="coerce").to_numpy()
    b = pd.to_numeric(pd.Series(b), errors="coerce").to_numpy()
    wa = np.ones(len(a)) if wa is None else np.asarray(wa, dtype=float)
    wb = np.ones(len(b)) if wb is None else np.asarray(wb, dtype=float)
    ok_a, ok_b = np.isfinite(a), np.isfinite(b)
    a, b, wa, wb = a[ok_a], b[ok_b], wa[ok_a], wb[ok_b]
    if len(a) < 2 or len(b) < 2 or wa.sum() <= 0 or wb.sum() <= 0:
        return np.nan
    ma = np.average(a, weights=wa)
    mb = np.average(b, weights=wb)
    va = np.average((a - ma) ** 2, weights=wa)
    vb = np.average((b - mb) ** 2, weights=wb)
    den = np.sqrt((va + vb) / 2)
    return float((ma - mb) / den) if den > 0 else np.nan


# ----------------------------------------------------------------------
# figures
# ----------------------------------------------------------------------
def fig_love(bal):
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    y = np.arange(len(bal))[::-1]
    ax.axvline(0, color="#333333", linewidth=0.9, zorder=1)
    for x in (-0.10, 0.10):
        ax.axvline(x, color="#B0B0B0", linestyle=(0, (4, 3)), linewidth=0.8, zorder=1)
    pre = bal["smd_before"].to_numpy()
    post = bal["smd_after"].to_numpy()
    ax.scatter(pre, y, s=26, color=OI_VERM, zorder=3, label=bal["legend_before"].iloc[0])
    ax.scatter(post, y, s=26, color=OI_BLUE, marker="D", zorder=3,
               label=bal["legend_after"].iloc[0])
    for yi, a, b in zip(y, pre, post):
        ax.plot([a, b], [yi, yi], color="#BBBBBB", linewidth=0.7, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels(bal["covariate_label"], fontsize=8)
    lim = max(0.12, float(np.nanmax(np.abs(np.r_[pre, post]))) * 1.15)
    ax.set_xlim(-lim, lim)
    ax.set_xlabel("Standardized mean difference (treated \u2212 control)")
    clean_axes(ax)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.995), ncol=2,
              frameon=False, fontsize=8, handletextpad=0.4, columnspacing=1.6,
              borderaxespad=0.0)
    fig.text(0.005, 1.135, "Covariate balance before and after CEM weighting, "
             "Charlotte tree cohort", fontsize=10.5, fontweight="bold",
             ha="left", va="bottom")
    n_t, n_tm, n_c, w_c = (bal["n_treated"].iloc[0], bal["n_treated_matched"].iloc[0],
                           bal["n_control_units"].iloc[0],
                           bal["n_control_weighted"].iloc[0])
    n_pool = int(bal["n_control_pool"].iloc[0])
    fig.text(0.005, 1.062,
             f"Per-cohort SMDs averaged over treated trees. Never-treated control "
             f"pool n = {n_pool:,}, carrying {w_c:,.0f} of matched weight;",
             fontsize=7.4, color=OI_GREY, ha="left", va="bottom")
    fig.text(0.005, 1.036,
             f"matched control units n = {n_c:,}. Dashed guides at \u00b10.10; "
             f"diamonds left of the line are better balanced.",
             fontsize=7.4, color=OI_GREY, ha="left", va="bottom")
    fig.tight_layout(rect=[0, 0, 1, 0.99])
    save(fig, FIG_LOVE)


# ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all",
                    choices=["all", "cohorts", "cem", "balance", "figs"])
    args = ap.parse_args()
    os.makedirs(TABLES, exist_ok=True)
    os.makedirs(FIGS, exist_ok=True)

    df = load_phase2()

    if args.stage in ("all", "cohorts", "cem", "balance"):
        log("Step 3.1  staggered cohorts")
        df = build_cohorts(df)
        df = add_baseline(df)
        df["bldg_base"] = df["baseline_year"].map(
            lambda y: np.nan if not np.isfinite(y) else 0.0)
        for a, b in INTERVALS:
            m = df["baseline_year"] == a
            df.loc[m, "bldg_base"] = pd.to_numeric(
                df.loc[m, f"bldg_cover_{a}"], errors="coerce")
            df.loc[m, "svf_base"] = pd.to_numeric(
                df.loc[m, f"SVF_{a}"], errors="coerce")
            df.loc[m, "pave_base"] = pd.to_numeric(
                df.loc[m, f"pct_pavement_{a}"], errors="coerce")
        check_unique(df, "after cohort assignment")
        cols = (["Tree_ID", "Group", "X_Coord", "Y_Coord", "LCZ", "LCZ_class",
                 "func_group", "genus", "cohort", "first_treat_interval",
                 "baseline_year", "n_spike_intervals", "cover_change_2002_2025",
                 "H_base_m", "V_base_m3", "bldg_base", "svf_base", "pave_base"]
                + [f"d_cover_{a}_{b}" for a, b in INTERVALS]
                + [f"bldg_cover_{y}" for y in YEARS])
        df[cols].to_csv(OUT_31, index=False, encoding="utf-8")
        log(f"table: {OUT_31} ({len(df):,} rows x {len(cols)} columns)")

    if args.stage in ("all", "cem", "balance", "figs"):
        if not os.path.exists(OUT_31):
            raise SystemExit("run --stage cohorts first")
        d31 = pd.read_csv(OUT_31, low_memory=False)
        raw = pd.read_csv(
            STEP22, usecols=["Tree_ID"] + [f"H_{y}_m" for y in YEARS]
            + [f"Vol_{y}_m" for y in VOL_YEARS], low_memory=False)
        d31 = d31.merge(raw, on="Tree_ID", how="left", validate="one_to_one")
        site = pd.read_csv(
            STEP13, usecols=["Tree_ID"] + [f"SVF_{y}" for y in YEARS]
            + [f"pct_pavement_{y}" for y in YEARS], low_memory=False)
        d31 = d31.merge(site, on="Tree_ID", how="left", validate="one_to_one")
        for c in ("H_base_m", "V_base_m3", "bldg_base", "svf_base", "pave_base"):
            d31[c] = pd.to_numeric(d31[c], errors="coerce")
        # per-cohort candidate pools, with the baseline covariates read at the
        # start year of that cohort (controls included)
        blocks = {}
        for a, b in INTERVALS:
            key = f"{a}-{b}"
            sub = d31[d31["cohort"].isin([key, "never_treated"])]
            if len(sub):
                blocks[key] = baseline_at(sub, a)
        matched = None
        frames = None
        if args.stage in ("all", "cem", "balance"):
            log("Step 3.2  coarsened exact matching")
            hw, vb, frames, keep = choose_bins(d31)
            log(f"  chosen coarsening: height {hw:.1f} m bins, volume "
                f"{vb} quantile bins ({100*keep:.1f} % of treated retained)")
            for key, n_in, t_ok, c_ok in frames:
                log(f"    {key}: treated {len(t_ok):,} of {n_in:,} matched, "
                    f"controls {len(c_ok):,} units / "
                    f"{c_ok['weight'].sum():,.0f} weighted")
            matched = assemble_matched(frames)
            if args.stage in ("all", "cem"):
                check_unique(matched, "after CEM weighting")
            mcols = (["Tree_ID", "Group", "X_Coord", "Y_Coord", "LCZ", "LCZ_class",
                      "func_group", "cohort", "matched_cohort", "role", "weight",
                      "H_base_m", "V_base_m3", "bldg_base", "svf_base", "pave_base"]
                     + (["n_cohorts"] if "n_cohorts" in matched.columns else []))
            if args.stage in ("all", "cem"):
                matched[mcols].to_csv(OUT_32, index=False, encoding="utf-8")
                log(f"table: {OUT_32} ({len(matched):,} rows, "
                    f"{int((matched.role=='treated').sum()):,} treated, "
                    f"{int((matched.role=='control').sum()):,} controls)")

        log("Step 3.3  weighted covariate balance")
        if args.stage == "figs":
            bal = pd.read_csv(OUT_33, low_memory=False)
            fig_love(bal)
            for f in os.listdir(FIGS):
                if f.lower().endswith(".png"):
                    try:
                        os.remove(os.path.join(FIGS, f))
                        log(f"removed PNG {f}")
                    except OSError:
                        pass
            return
        if matched is None:
            matched = pd.read_csv(OUT_32, low_memory=False)
        t_all = d31[d31["cohort"].isin([f"{a}-{b}" for a, b in INTERVALS])]
        c_pool = d31[d31["cohort"] == "never_treated"]
        t_m = matched[matched["role"] == "treated"]
        c_m = matched[matched["role"] == "control"]

        # SMDs are computed inside each staggered cohort, against that cohort's
        # own baseline year, and then averaged over treated trees.  This keeps
        # the control pool counted once (a control that serves several windows
        # is not multiplied in the before-matching comparison).
        rows = []
        for col, label in COVARS:
            pre_num = pre_den = post_num = post_den = 0.0
            for key, block in blocks.items():
                t_k = block[block["cohort"] == key]
                c_k = block[block["cohort"] == "never_treated"]
                w_k = len(t_k)
                if not w_k or not len(c_k):
                    continue
                a_pre = smd(t_k[col], c_k[col])
                fr = next((f for f in (frames or []) if f[0] == key), None)
                if fr is not None and len(fr[2]) and len(fr[3]):
                    mt, mc = fr[2], fr[3]
                    a_post = smd(mt[col], mc[col], wb=mc["weight"].to_numpy())
                else:
                    a_post = np.nan
                if np.isfinite(a_pre):
                    pre_num += w_k * a_pre
                    pre_den += w_k
                if np.isfinite(a_post):
                    post_num += w_k * a_post
                    post_den += w_k
            pre = pre_num / pre_den if pre_den else np.nan
            post = post_num / post_den if post_den else np.nan
            rows.append(dict(covariate=col, covariate_label=label,
                             smd_before=pre, smd_after=post,
                             abs_before=abs(pre) if np.isfinite(pre) else np.nan,
                             abs_after=abs(post) if np.isfinite(post) else np.nan))
        bal = pd.DataFrame(rows)
        bal["n_treated"] = len(t_all)
        bal["n_control_pool"] = len(c_pool)
        bal["n_treated_matched"] = len(t_m)
        bal["n_control_units"] = len(c_m)
        bal["n_control_weighted"] = float(c_m["weight"].sum())
        bal["legend_before"] = f"Before CEM (treated n = {len(t_all):,})"
        bal["legend_after"] = (f"CEM weighted (treated n = {len(t_m):,}, "
                               f"control n = {c_m['weight'].sum():,.0f})")
        bal.to_csv(OUT_33, index=False, encoding="utf-8")
        log(f"table: {OUT_33} ({len(bal)} covariates)")
        for _, r in bal.iterrows():
            log(f"    {r['covariate_label']:<34} SMD before {r['smd_before']:+.3f} "
                f" after {r['smd_after']:+.3f}")

        fig_love(bal)

        for f in os.listdir(FIGS):
            if f.lower().endswith(".png"):
                try:
                    os.remove(os.path.join(FIGS, f))
                    log(f"removed PNG {f}")
                except OSError:
                    pass


if __name__ == "__main__":
    main()
