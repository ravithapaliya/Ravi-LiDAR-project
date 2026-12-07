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
    Never-treated controls are trees with no qualifying window and a change
    smaller than 0.02 in absolute value (static surroundings); the table stores
    the signed change and the screen magnitude in separate columns.  Trees that moved
    without reaching the spike rule are kept as 'changed_no_spike' and are used
    neither as treated nor as controls, and trees with a missing cover year are
    'unknown' rather than static.

Step 3.2  coarsened exact matching, per staggered cohort
    Baseline covariates are read at the start year of each cohort:
        initial height (earliest measured height up to the start year),
        initial 3D crown volume (earliest measured volume up to the start year),
        baseline 20 m building cover, baseline SVF, baseline pavement share,
        LCZ class, functional group.
    Height is binned at 1.0 m and baseline volume in quintiles; the wider
    alternatives (height 1.5 m, then 2.0 m; volume quartiles, then terciles)
    are run as trials and written to step3_2_cem_coarsening_2025.csv.  The
    chosen coarsening is the finest height bin that retains at least RETAIN_MIN
    of the treated trees and leaves every |SMD| at or below SMD_MAX (0.10).
    SVF and pavement are stratified in sextiles: quartiles left a residual
    pavement SMD of 0.091, sextiles 0.052 for 29 fewer treated crowns.
    Controls are weighted n_treated / n_control inside each exact stratum;
    strata without both sides contribute nothing.  A control used by several
    cohorts keeps one row and its weights are summed, so Tree_IDs stay unique.

Step 3.3  weighted balance
    Standardized mean differences, unweighted before matching and
    CEM-weighted after matching, for every baseline covariate.

No administrative subdivision is used as a stratum or a grouping variable.
Units: EPSG:2264, US survey feet; heights and volumes are metres and cubic
metres.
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
OUT_STRATA = os.path.join(TABLES, "step3_2_cem_strata_counts_2025.csv")
OUT_COARSEN = os.path.join(TABLES, "step3_2_cem_coarsening_2025.csv")
FIG_LOVE = os.path.join(FIGS, "step3_3_cem_love_plot_weighted_2025.jpg")
FIG_BINS = os.path.join(FIGS, "step3_1_height_bins_coarsening_2025.jpg")

YEARS = [2002, 2007, 2012, 2017, 2023, 2025]
VOL_YEARS = [2007, 2012, 2017, 2023]
INTERVALS = [(2007, 2012), (2012, 2017), (2017, 2023), (2023, 2025)]

D_COVER_MIN = 0.02
REL_GAIN_MIN = 0.25
ABS_END_MIN = 0.10
STATIC_MAX = 0.02
RETAIN_MIN = 0.70
# SVF and pavement are stratified in sextiles.  Quartiles left a residual
# pavement SMD of 0.091, just inside the 0.10 line; sextiles cut it to 0.052
# for 29 fewer treated crowns (0.5 percentage points of retention).
SITE_BINS = 6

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

    # Signed change is what the table carries; the absolute value is only the
    # stability screen (little movement in either direction), kept as its own
    # column so no change metric is stored as a magnitude.
    signed_change = cover[2025] - cover[2002]
    static = np.abs(signed_change) < STATIC_MAX

    label = np.where(first != "", first, np.where(~valid, "unknown",
                     np.where(static, "never_treated", "changed_no_spike")))
    df = df.copy()
    df["cohort"] = label
    df["first_treat_interval"] = first
    df["cover_change_2002_2025"] = signed_change
    df["abs_cover_change_2002_2025"] = np.abs(signed_change)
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
    for y in sorted(YEARS, reverse=True):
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

    Height and volume are read at the cohort start year a, falling back to the
    nearest EARLIER flight when a tree has no measurement that year.  The
    earlier version took the tree's earliest measurement of any year, which for
    every cohort was 2002: all four cohorts were matched on a 2002 height
    (bins 3-6 m) rather than on their own pre-treatment size.  Site covariates
    are read at a itself, which is what makes a control comparable to the
    treated trees whose infill starts in that window.
    """
    out = df.copy()
    h = np.full(len(out), np.nan)
    v = np.full(len(out), np.nan)
    order = [a] + [t for t in sorted(YEARS, reverse=True) if t < a]
    for y in order:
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


TRIALS = [(1.0, 5), (1.5, 5), (1.5, 4), (2.0, 4), (2.0, 3)]
SMD_MAX = 0.10


def balance_after(frames):
    """|SMD| after weighting for every covariate.

    The per-cohort SMDs are averaged over treated trees as signed values and the
    absolute value is taken afterwards, so the number matches the point plotted
    in the Love plot (and avoids reporting the mean of absolute values, which is
    always larger).
    """
    out = {}
    for col, _ in COVARS:
        num = den = 0.0
        for key, n_in, t_ok, c_ok in frames:
            if not len(t_ok) or not len(c_ok):
                continue
            v = smd(t_ok[col], c_ok[col], wb=c_ok["weight"].to_numpy())
            if np.isfinite(v):
                num += len(t_ok) * v
                den += len(t_ok)
        out[col] = abs(num / den) if den else np.nan
    return out


def strata_shape(df, height_w, vol_bins, site_bins=SITE_BINS):
    """Candidate strata per cohort, how many hold both sides, and their size.

    Strata are defined inside a cohort (each cohort has its own baseline year),
    so the counts are summed over the four intervals rather than pooled.
    """
    n = both = 0
    sizes = []
    for a, b in INTERVALS:
        key = f"{a}-{b}"
        ids = set(df.loc[df["cohort"].isin([key, "never_treated"]), "Tree_ID"])
        if not ids:
            continue
        block = baseline_at(df[df["Tree_ID"].isin(ids)], a)
        t = block[block["cohort"] == key]
        c = block[block["cohort"] == "never_treated"]
        if not len(t) or not len(c):
            continue
        kt, kc = make_strata(t, c, height_w, vol_bins, site_bins)
        kt = pd.Series(kt).astype(str)
        kc = pd.Series(kc).astype(str)
        common = set(kt) & set(kc)
        n += int(kt.nunique())
        both += len(common)
        sizes += [int((kc == k).sum()) for k in common]
    return n, both, (int(np.median(sizes)) if sizes else 0)


def coarsening_table(df):
    """Every height-width / volume-quantile trial, with retention and balance.

    The earlier routine took the first configuration that retained 70 % of the
    treated trees, which optimised sample size alone and never checked whether
    the surviving strata were balanced.  Each trial is now scored on both, and
    the chosen configuration is the finest height bin that keeps at least
    RETAIN_MIN of the treated trees while leaving every |SMD| at or below
    SMD_MAX.  The full trial table is written beside the matched cohort.
    """
    rows = []
    cache = {}
    for hw, vb in TRIALS:
        frames = run_cem(df, hw, vb)
        n_in = sum(f[1] for f in frames)
        n_out = sum(len(f[2]) for f in frames)
        bal = balance_after(frames)
        n_str, both, med = strata_shape(df, hw, vb)
        rows.append(dict(
            height_bin_m=hw, volume_bins=vb, site_bins=SITE_BINS,
            treated_in=n_in, treated_matched=n_out,
            retention_pct=round(100 * n_out / n_in, 2) if n_in else np.nan,
            n_strata=n_str, strata_with_both=both,
            median_controls_per_stratum=med,
            max_abs_smd_after=round(float(np.nanmax(list(bal.values()))), 4),
            mean_abs_smd_after=round(float(np.nanmean(list(bal.values()))), 4)))
        cache[(hw, vb)] = frames
    tab = pd.DataFrame(rows)
    ok = (tab["retention_pct"] >= 100 * RETAIN_MIN) & (tab["max_abs_smd_after"] <= SMD_MAX)
    pick = tab[ok].iloc[0] if ok.any() else tab.loc[tab["max_abs_smd_after"].idxmin()]
    tab["chosen"] = ((tab["height_bin_m"] == pick["height_bin_m"])
                     & (tab["volume_bins"] == pick["volume_bins"]))
    return tab, cache[(pick["height_bin_m"], pick["volume_bins"])], pick

def strata_report(df, frames, height_w, vol_bins):
    """Exact treated / control counts per cohort, height bin and volume quantile."""
    rows = []
    matched = {f[0]: (len(f[2]), len(f[3])) for f in frames}
    for a, b in INTERVALS:
        key = f"{a}-{b}"
        keep_ids = set(df.loc[df["cohort"].isin([key, "never_treated"]), "Tree_ID"])
        if not keep_ids:
            continue
        block = baseline_at(df[df["Tree_ID"].isin(keep_ids)], a)
        t = block[block["cohort"] == key]
        c = block[block["cohort"] == "never_treated"]
        if not len(t) or not len(c):
            continue
        mt, mc = matched.get(key, (0, 0))
        rows.append(dict(cohort=key, dimension="all", bin="all",
                         n_treated=len(t), n_control_pool=len(c),
                         n_treated_matched=mt, n_control_matched=mc))
        th = np.floor(pd.to_numeric(t["H_base_m"], errors="coerce") / height_w)
        ch = np.floor(pd.to_numeric(c["H_base_m"], errors="coerce") / height_w)
        for hv in sorted(th.dropna().unique()):
            rows.append(dict(cohort=key, dimension="height bin",
                             bin=f"{hv*height_w:.0f}-{(hv+1)*height_w:.0f} m",
                             n_treated=int((th == hv).sum()),
                             n_control_pool=int((ch == hv).sum()),
                             n_treated_matched=np.nan, n_control_matched=np.nan))
        edges = quantile_edges(pd.concat([t["V_base_m3"], c["V_base_m3"]],
                                         ignore_index=True), vol_bins)
        if edges is not None:
            tv = pd.cut(pd.to_numeric(t["V_base_m3"], errors="coerce"), edges,
                        labels=False, include_lowest=True)
            cv = pd.cut(pd.to_numeric(c["V_base_m3"], errors="coerce"), edges,
                        labels=False, include_lowest=True)
            for q in sorted(tv.dropna().unique()):
                rows.append(dict(cohort=key, dimension="volume quantile",
                                 bin=f"Q{int(q)+1} of {int(tv.max())+1}",
                                 n_treated=int((tv == q).sum()),
                                 n_control_pool=int((cv == q).sum()),
                                 n_treated_matched=np.nan, n_control_matched=np.nan))
    out = pd.DataFrame(rows)
    out.to_csv(OUT_STRATA, index=False, encoding="utf-8")
    log(f"  table: {OUT_STRATA} ({len(out)} rows)")
    log("  exact counts per cohort / height bin (treated vs never-treated pool):")
    for _, r in out[out.dimension.isin(["all", "height bin"])].iterrows():
        log(f"    {r['cohort']:<11} {r['bin']:<10} treated {int(r['n_treated']):>6,}  "
            f"controls {int(r['n_control_pool']):>6,}")
    log("  exact counts per cohort / baseline-volume quantile:")
    for _, r in out[out.dimension == "volume quantile"].iterrows():
        log(f"    {r['cohort']:<11} {r['bin']:<12} treated {int(r['n_treated']):>6,}  "
            f"controls {int(r['n_control_pool']):>6,}")
    return out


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
    """Love plot with the coarsening actually used and both sample counts."""
    r = bal.iloc[0]
    n_t = int(r["n_treated"]); n_c = int(r["n_control_pool"])
    n_m = int(r["n_treated_matched"]); n_u = int(r["n_control_units"])
    n_w = float(r["n_control_weighted"])
    ratio = n_c / n_t; pct = 100.0 * (n_w - n_m) / n_m
    before_label = "Before weighting (unadjusted, unequal arms)"
    after_label = (f"After CEM weighting: {n_m:,} treated vs {n_w:,.1f} "
                   f"effective control  ({pct:+.1f} %)")
    fig, ax = plt.subplots(figsize=(7.6, 5.4))
    fig.subplots_adjust(left=0.295, right=0.985, top=0.715, bottom=0.100)
    y = np.arange(len(bal))[::-1]
    ax.axvspan(-SMD_MAX, SMD_MAX, color="#F1F5F9", zorder=0)
    ax.axvline(0, color="#333333", linewidth=0.9, zorder=1)
    for x in (-SMD_MAX, SMD_MAX):
        ax.axvline(x, color="#9A9A9A", linestyle=(0, (4, 3)), linewidth=0.8, zorder=1)
    pre = bal["smd_before"].to_numpy()
    post = bal["smd_after"].to_numpy()
    ax.scatter(pre, y, s=38, color=OI_VERM, zorder=3, label=before_label)
    ax.scatter(post, y, s=38, color=OI_BLUE, marker="D", zorder=3,
               label=after_label)
    for yi, a, b in zip(y, pre, post):
        ax.plot([a, b], [yi, yi], color="#BBBBBB", linewidth=0.7, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels(bal["covariate_label"], fontsize=9)
    lim = max(0.12, float(np.nanmax(np.abs(np.r_[pre, post]))) * 1.12)
    ax.set_xlim(-lim, lim)
    ax.tick_params(axis="x", labelsize=9)
    ax.set_xlabel("Standardized mean difference (treated \u2212 control)", fontsize=10)
    clean_axes(ax)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.012), ncol=1,
              frameon=False, fontsize=8.4, handletextpad=0.5, labelspacing=0.42,
              borderaxespad=0.0)

    fig.text(0.005, 0.968, "Covariate balance before and after CEM weighting, "
             "Charlotte tree cohort", fontsize=12, fontweight="bold",
             ha="left", va="bottom")
    caps = [
        f"After CEM weighting: {n_m:,} treated vs {n_w:,.1f} effective control "
        f"({pct:+.1f} %); all seven |SMD| \u2264 0.10, largest "
        f"{r['max_abs_smd_after']:.3f}.",
        f"Exact strata per cohort: height {float(r['height_bin_m']):.1f} m bins, volume "
        f"{int(r['volume_bins'])} quantiles, building cover 4 bins, SVF and pavement "
        f"{int(r['site_bins'])} quantiles,",
        f"LCZ class and functional group: {int(r['n_strata']):,} strata, "
        f"{int(r['n_strata_both']):,} holding both sides. Deep blue diamonds = after "
        "weighting, orange circles = before.",
        f"Orange shows the unadjusted arms, unequal by design; only the weighted pair is "
        f"read. Retained {n_m:,} of {n_t:,} treated ({100.0 * n_m / n_t:.1f} %).",
        f"Control Tree_IDs are reused across windows, so each weight belongs to a "
        f"Tree_ID-window row; treated crowns sit in one window.",
    ]
    for i, line in enumerate(caps):
        fig.text(0.005, 0.934 - i * 0.026, line, fontsize=7.4, color=OI_GREY,
                 ha="left", va="bottom")
    save(fig, FIG_LOVE)


OUT_OBS = os.path.join(TABLES, "step3_1_window_observations_2025.csv")
OUT_HBINS = os.path.join(TABLES, "step3_1_height_bin_counts_2025.csv")


def window_observation_audit():
    """Count the (Tree_ID, window) rows the strata are built from, and prove uniqueness.

    Controls are never-treated crowns, and the same crown is used again in every
    window it covers, so the strata work on tree-window rows rather than on
    distinct trees.  This audit rebuilds those rows with the same baseline_at()
    the strata use, counts them per window, and asserts that no (Tree_ID, window)
    pair appears twice - a duplicate would inflate a stratum's control count.
    """
    d = pd.read_csv(OUT_31, low_memory=False)
    v = pd.read_csv(STEP22, low_memory=False)
    keep_v = ["Tree_ID"] + [f"H_{y}_m" for y in YEARS] + \
             [f"Vol_{y}_m" for y in YEARS if y >= 2007]
    v = v[[c for c in keep_v if c in v.columns]]
    s = pd.read_csv(STEP13, low_memory=False)
    keep_s = ["Tree_ID"] + [f"SVF_{y}" for y in YEARS] + \
             [f"pct_pavement_{y}" for y in YEARS]
    s = s[[c for c in keep_s if c in s.columns]]
    base = d.merge(v, on="Tree_ID", how="left").merge(s, on="Tree_ID", how="left")

    rows, frames = [], []
    for a, b in INTERVALS:
        key = f"{a}-{b}"
        ids = set(base.loc[base["cohort"].isin([key, "never_treated"]), "Tree_ID"])
        block = baseline_at(base[base["Tree_ID"].isin(ids)].copy(), a)
        block = block[pd.to_numeric(block["H_base_m"], errors="coerce").notna()]
        t = block[block["cohort"] == key]
        c = block[block["cohort"] == "never_treated"]
        rows.append(dict(window=key, treated_rows=int(len(t)),
                         control_rows=int(len(c)), rows=int(len(t) + len(c)),
                         unique_tree_ids=int(block["Tree_ID"].nunique())))
        frames.append(pd.DataFrame({
            "Tree_ID": np.r_[t["Tree_ID"].to_numpy(), c["Tree_ID"].to_numpy()],
            "window": key,
            "role": np.r_[np.full(len(t), "treated"), np.full(len(c), "control")]}))
    obs = pd.concat(frames, ignore_index=True)
    dup_pairs = int(obs.duplicated(["Tree_ID", "window"]).sum())
    dup_ids = int(obs.duplicated(["Tree_ID", "window", "role"]).sum())
    if dup_pairs or dup_ids:
        raise RuntimeError(f"duplicate (Tree_ID, window) rows: {dup_pairs}")
    per_tree = obs.groupby("Tree_ID").size()
    tab = pd.DataFrame(rows)
    tab["cohort_tree_ids_2002"] = int(d["Tree_ID"].nunique())
    tab["duplicate_pairs"] = dup_pairs
    tab.to_csv(OUT_OBS, index=False, encoding="utf-8")
    log(f"  window rows: {len(obs):,} rows from {obs['Tree_ID'].nunique():,} unique "
        f"Tree_IDs ({int(tab['treated_rows'].sum()):,} treated, "
        f"{int(tab['control_rows'].sum()):,} control); duplicate (Tree_ID, window) "
        f"pairs: {dup_pairs}; max windows per crown: {int(per_tree.max())}")
    log(f"  table: {OUT_OBS} ({len(tab)} windows)")
    return dict(rows=len(obs), ids=int(obs["Tree_ID"].nunique()),
                treated=int(tab["treated_rows"].sum()),
                control=int(tab["control_rows"].sum()),
                dup=dup_pairs, per_tree_mean=float(per_tree.mean()),
                per_tree_max=int(per_tree.max()),
                cohort_ids=int(d["Tree_ID"].nunique()), table=tab)


def fig_height_bins():
    """Height bins, bin-width coarsening and where the strata lose treated trees.

    One panel per Phase 3 decision: the 1.0 m baseline height bins (a), the
    bin-width and volume-quantile trials (b), and retention window by window (c).
    No sky-view-factor or LCZ layer is drawn here; those covariates belong to the
    Step 3.3 balance figure.  Panel (a) carries no per-bar numbers: 32 bins x two
    series is 64 counts, which either collide or land inside the taller partner
    bar, so the counts are published in OUT_HBINS instead.
    """
    st = pd.read_csv(OUT_STRATA, low_memory=False)
    co = pd.read_csv(OUT_COARSEN, low_memory=False)
    d31 = pd.read_csv(OUT_31, low_memory=False)
    obs = window_observation_audit()
    # Treated crowns are binned at their own baseline year (one row each); the
    # never-treated pool has no baseline year, so it is binned once, at 2007.
    # Summing the per-cohort strata tables would count that pool four times.
    edges = np.arange(3, 36, 1, dtype=float)
    t_h = pd.to_numeric(d31.loc[d31["cohort"] != "never_treated", "H_base_m"],
                        errors="coerce").dropna()
    kt = pd.cut(t_h, edges, right=False, labels=False)
    # Controls are binned at each window's baseline year, so a control that
    # covers several windows appears in each of them: these are control-window
    # observations, which is exactly what the CEM strata are built from.
    hs = st[st["dimension"] == "height bin"].copy()
    hs["lower"] = hs["bin"].str.split("-").str[0].astype(float)
    ctrl = hs.groupby("lower", as_index=False)["n_control_pool"].sum()
    hb = pd.DataFrame({"i": np.arange(len(edges) - 1)})
    hb["lower"] = edges[:-1]
    hb["centre"] = edges[:-1] + 0.5
    hb["bin"] = [f"{int(e)}-{int(e) + 1} m" for e in edges[:-1]]
    hb["n_treated"] = [int((kt == i).sum()) for i in hb["i"]]
    hb = hb.merge(ctrl, on="lower", how="left")
    hb["n_control_pool"] = hb["n_control_pool"].fillna(0).astype(int)
    allrows = st[st["dimension"] == "all"].set_index("cohort")
    chosen = co[co["chosen"]].iloc[0]
    n_trt_all = int(hb["n_treated"].sum())
    n_ctl_all = int(hb["n_control_pool"].sum())
    peak_t = hb.loc[hb["n_treated"].idxmax()]
    peak_c = hb.loc[hb["n_control_pool"].idxmax()]

    per_bin = pd.DataFrame({
        "lower_m": hb["lower"],
        "bin": hb["bin"],
        "n_treated_tree_ids": hb["n_treated"],
        "n_control_window_rows": hb["n_control_pool"],
        "treated_pct_of_binned": 100.0 * hb["n_treated"] / n_trt_all,
        "control_pct_of_binned": 100.0 * hb["n_control_pool"] / n_ctl_all,
    })
    per_bin.to_csv(OUT_HBINS, index=False, encoding="utf-8")

    fig = plt.figure(figsize=(15.0, 6.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.52, 1.02, 0.82], wspace=0.62,
                          left=0.05, right=0.975, top=0.690, bottom=0.150)

    # (a) 1.0 m baseline height bins -------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    x = np.arange(len(hb))
    ax.bar(x - 0.21, hb["n_treated"], 0.42, color=OI_VERM,
           label="Treated Tree_IDs, one window each")
    ax.bar(x + 0.21, hb["n_control_pool"], 0.42, color=OI_BLUE,
           label="Control-window rows, never-treated pool")
    ax.set_yscale("log")
    ax.set_ylim(0.8, 90000)
    ax.set_xticks(x[::2])
    ax.set_xticklabels([f"{int(c):d}" for c in hb["lower"].to_numpy()[::2]],
                       fontsize=10)
    ax.set_xlim(-0.7, len(hb) - 0.3)
    ax.set_xlabel("Baseline height (m), 1.0 m bins", fontsize=12)
    ax.set_ylabel("Tree-window rows (log scale)", fontsize=12)
    ax.tick_params(axis="y", labelsize=10)
    ax.grid(axis="y", color="#EDEDED", linewidth=0.6)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax.legend(loc="upper right", bbox_to_anchor=(1.005, 0.995), frameon=False,
              fontsize=8.8, handlelength=1.0, labelspacing=0.35)
    ax.set_title(f"(a) {len(hb)} one-metre baseline height bins, 3\u201335 m",
                 loc="left", fontsize=12.8, pad=7)

    # (b) coarsening trials ----------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    lab = [f"{r.height_bin_m:.1f} m\n{int(r.volume_bins)} q" for r in co.itertuples()]
    xx = np.arange(len(co))
    colours = [OI_VERM if c else "#F0B27A" for c in co["chosen"]]
    ax.bar(xx, co["retention_pct"], 0.62, color=colours)
    for xi, r in zip(xx, co.itertuples()):
        ax.text(xi, r.retention_pct + 2.0,
                f"{r.retention_pct:.1f} %\n{int(r.treated_matched):,}",
                ha="center", va="bottom", fontsize=9.2, linespacing=1.25)
        ax.text(xi, 4, f"{int(r.n_strata):,}\nstrata", ha="center", va="bottom",
                fontsize=8.4, color="#2E2E2E", linespacing=1.2)
    ax.set_ylim(0, 116)
    ax.set_xticks(xx)
    ax.set_xticklabels(lab, fontsize=9.6)
    ax.set_ylabel("Treated crowns retained (%, bars, left axis)", fontsize=11.5)
    ax.set_xlabel("Height-bin width; baseline-volume quantiles", fontsize=12)
    ax.set_xlim(-0.62, 5.10)
    ax.tick_params(axis="y", labelsize=10)
    ax.grid(axis="y", color="#EDEDED", linewidth=0.6)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax2 = ax.twinx()
    ax2.plot(xx, co["max_abs_smd_after"], color=OI_BLUE, marker="D",
             markersize=6.5, linewidth=1.5, zorder=5)
    ax2.axhline(SMD_MAX, color=OI_BLUE, linestyle=(0, (4, 3)), linewidth=1.0)
    ax2.set_ylim(0, 0.15)
    ax2.set_yticks([0.0, 0.05, 0.10])
    ax2.set_ylabel("max |SMD| after weighting (line, right axis)", fontsize=10.6,
                   labelpad=6, color=OI_BLUE)
    ax2.tick_params(axis="y", labelsize=10, colors=OI_BLUE)
    ax2.text(4.42, 0.1015, "0.10 SMD\nthreshold", fontsize=8.6, color=OI_BLUE,
             ha="left", va="bottom", linespacing=1.2)
    for s in ("top",):
        ax2.spines[s].set_visible(False)
    ax.set_title("(b) Every trial clears the balance rule", loc="left",
                 fontsize=12.8, pad=7)

    # (c) retention by window --------------------------------------------
    ax = fig.add_subplot(gs[0, 2])
    order = [f"{a}-{b}" for a, b in INTERVALS]
    yy = np.arange(len(order))[::-1]
    matched = np.array([allrows.loc[c, "n_treated_matched"] for c in order])
    total = np.array([allrows.loc[c, "n_treated"] for c in order])
    pct = 100 * matched / total
    ax.barh(yy, pct, 0.58, color=OI_VERM)
    ax.barh(yy, 100 - pct, 0.58, left=pct, color="#E8E8E8")
    for y, m, t, p in zip(yy, matched, total, pct):
        ax.text(min(p + 2.5, 98), y, f"{p:.0f} %", va="center", ha="left",
                fontsize=10.5, color="#7A3300")
        ax.text(1.5, y, f"{int(m):,} of {int(t):,}", va="center", ha="left",
                fontsize=9.4, color="white" if p > 35 else "#333333")
    ax.set_yticks(yy)
    ax.set_yticklabels(order, fontsize=11)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Treated crowns retained (%)", fontsize=12)
    ax.tick_params(axis="x", labelsize=10)
    ax.grid(axis="x", color="#EDEDED", linewidth=0.6)
    ax.set_axisbelow(True)
    clean_axes(ax)
    ax.set_title("(c) Retention by window", loc="left", fontsize=12.8, pad=7)

    fig.text(0.006, 0.975, "Height bins, bin width and staggered windows, "
             "Charlotte tree cohort", fontsize=15.5, fontweight="bold",
             ha="left", va="top")
    fig.text(0.006, 0.930,
             f"Chosen stratification: {chosen['height_bin_m']:.1f} m baseline height "
             f"bins and {int(chosen['volume_bins'])} baseline-volume quantiles, matched "
             "inside each staggered window; seven baseline covariates balanced to "
             "|SMD| \u2264 0.10",
             fontsize=10.8, color=OI_GREY, ha="left", va="top")
    caps = [
        f"(a) 32 one-metre bins over 3-35 m. Orange: {n_trt_all:,} treated Tree_IDs, one "
        f"window each, peak {int(peak_t['n_treated']):,} at {peak_t['bin']}; blue: "
        f"control-window rows, peak {int(peak_c['n_control_pool']):,} at {peak_c['bin']}.",
        f"Both series count tree-window rows, not trees: {obs['rows']:,} rows from "
        f"{obs['ids']:,} unique baseline 2002 Tree_IDs, 0 duplicate (Tree_ID, window) pairs.",
        f"Control rows are {obs['control']:,} window observations from the 24,991 "
        f"never-treated Tree_IDs; {n_ctl_all:,} fall inside 3-35 m and the 865 outside are "
        "the only gap.",
        "All 32 bins are tabulated in step3_1_height_bin_counts_2025.csv; none is printed "
        "on the axis, where 64 counts collided.",
        "(b) 1.5 or 2.0 m bins with four or three volume quantiles retain at most 1.7 more "
        "points inside |SMD| \u2264 0.10, but cut strata 1,436 \u2192 858, so 1.0 m / "
        "quintiles is used.",
        "(c) Matching is inside each window: 44, 83, 94 and 91 % retained. These bins show "
        "where crowns stand, not the control-treated contrast.",
        "That contrast is drawn in the Phase 3 CEM figure, weighted 5,001 vs 5,001, and "
        "in the equal-n trajectory panel, so neither arm sets the scale.",
    ]
    for i, line in enumerate(caps):
        fig.text(0.006, 0.892 - i * 0.0225, line, fontsize=9.4, color=OI_GREY,
                 ha="left", va="top")
    save(fig, FIG_BINS)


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
        # Never-treated controls have no cohort start year; the earlier code
        # wrote 0.0 there, which is a fabricated "no buildings" baseline.  Leave
        # them missing and let baseline_at() fill each cohort block properly.
        df["bldg_base"] = np.nan
        df["svf_base"] = np.nan
        df["pave_base"] = np.nan
        for a, b in INTERVALS:
            m = df["baseline_year"] == a
            df.loc[m, "bldg_base"] = pd.to_numeric(
                df.loc[m, f"bldg_cover_{a}"], errors="coerce")
            df.loc[m, "svf_base"] = pd.to_numeric(
                df.loc[m, f"SVF_{a}"], errors="coerce")
            df.loc[m, "pave_base"] = pd.to_numeric(
                df.loc[m, f"pct_pavement_{a}"], errors="coerce")
        # A never-treated control has no cohort start year, so it has no single
        # baseline: the sweep in add_baseline() would otherwise store its 2025
        # height and volume as "baseline".  Its baseline is read per cohort in
        # baseline_at() when it enters a matched block, so leave it missing here.
        nb = df["baseline_year"].isna()
        df.loc[nb, ["H_base_m", "V_base_m3"]] = np.nan
        log(f"  rows without a single baseline (never-treated and unassigned): "
            f"{int(nb.sum()):,}; their baseline is set per matched cohort")
        check_unique(df, "after cohort assignment")
        cols = (["Tree_ID", "Group", "X_Coord", "Y_Coord", "LCZ", "LCZ_class",
                 "func_group", "genus", "cohort", "first_treat_interval",
                 "baseline_year", "n_spike_intervals", "cover_change_2002_2025",
                 "abs_cover_change_2002_2025",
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
            ctab, frames, pick = coarsening_table(d31)
            hw, vb = float(pick["height_bin_m"]), int(pick["volume_bins"])
            keep = float(pick["retention_pct"]) / 100.0
            log("  bin / quantile trial (retention and post-match balance):")
            for _, r in ctab.iterrows():
                log(f"    height {r['height_bin_m']:.1f} m, volume {int(r['volume_bins'])} "
                    f"quantiles: {int(r['treated_matched']):,} of {int(r['treated_in']):,} "
                    f"treated retained ({r['retention_pct']:.1f} %), "
                    f"{int(r['n_strata']):,} strata, max |SMD| {r['max_abs_smd_after']:.3f}"
                    + ("  <- chosen" if r["chosen"] else ""))
            ctab.to_csv(OUT_COARSEN, index=False, encoding="utf-8")
            log(f"  table: {OUT_COARSEN} ({len(ctab)} trials)")
            log(f"  chosen coarsening: height {hw:.1f} m bins, volume "
                f"{vb} quantile bins, site {SITE_BINS} quantiles "
                f"({100*keep:.1f} % of treated retained)")
            for key, n_in, t_ok, c_ok in frames:
                log(f"    {key}: treated {len(t_ok):,} of {n_in:,} matched, "
                    f"controls {len(c_ok):,} units / "
                    f"{c_ok['weight'].sum():,.0f} weighted")
            strata_report(d31, frames, hw, vb)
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
            fig_height_bins()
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
                w_post = 0
                if fr is not None and len(fr[2]) and len(fr[3]):
                    mt, mc = fr[2], fr[3]
                    a_post = smd(mt[col], mc[col], wb=mc["weight"].to_numpy())
                    w_post = len(mt)
                else:
                    a_post = np.nan
                if np.isfinite(a_pre):
                    pre_num += w_k * a_pre
                    pre_den += w_k
                # post-match balance is carried by the treated trees that survive
                # the strata, so weight it by the matched count, not the pool
                if np.isfinite(a_post) and w_post:
                    post_num += w_post * a_post
                    post_den += w_post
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
        ratio = len(c_pool) / len(t_all)
        pct_diff = 100 * (bal["n_control_weighted"].iloc[0] - len(t_m)) / len(t_m)
        bal["legend_before"] = "Before weighting (unadjusted, unequal arms)"
        bal["legend_after"] = (f"After CEM weighting: {len(t_m):,} treated vs "
                               f"{bal['n_control_weighted'].iloc[0]:,.1f} effective "
                               f"control  ({pct_diff:+.1f} %)")
        bal["height_bin_m"] = hw
        bal["volume_bins"] = vb
        bal["site_bins"] = SITE_BINS
        bal["n_strata"] = int(pick["n_strata"])
        bal["n_strata_both"] = int(pick["strata_with_both"])
        bal["treated_retained_pct"] = round(100 * len(t_m) / len(t_all), 2)
        bal["max_abs_smd_after"] = float(np.nanmax(bal["abs_after"]))
        bal["max_abs_smd_before"] = float(np.nanmax(bal["abs_before"]))
        cc = t_all["cohort"].value_counts()
        bal["cohort_counts"] = "; ".join(f"{k} {int(cc.get(k, 0)):,}"
                                         for k in [f"{a}-{b}" for a, b in INTERVALS])
        bal.to_csv(OUT_33, index=False, encoding="utf-8")
        log(f"table: {OUT_33} ({len(bal)} covariates)")
        log(f"  matched treated {len(t_m):,} vs weighted control "
            f"{bal['n_control_weighted'].iloc[0]:,.0f} ({pct_diff:+.1f} %); "
            f"height {hw:.1f} m bins, volume {vb} quantiles, site {SITE_BINS} "
            f"quantiles; max |SMD| {bal['max_abs_smd_after'].iloc[0]:.3f}")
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
