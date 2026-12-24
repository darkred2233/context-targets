"""Figure 5 (180 x 114 mm, 1:1 double-column — Manuscript §2.4):
Internal-versus-external bidirectional-alarm generalization gap and hypergeometric
sparsity calibration of the 2022 temporal replay.

Panels:
  a (Hero): Broken-horizontal-axis (0-22% // 40-76%) per-study paired reversal
    dumbbell across 16 unified LOSO folds and 5 external P0 studies (shaded in
    validation teal), resolving low-rate external studies cleanly without cramped
    box-in-plot insets while preserving extreme internal outliers (Singh, Lawson).
  b: Coupled two-column raw reversal mini-matrix + zero-centered paired-difference
    forest plot (mean +/- 1 SE) across unified LOSO, unblinded P0 v3, and initial
    sealed blind P0.
  c: Top evidence-cutoff timeline strip (<=2022 freeze vs 2024+ curation) +
    inverted-y (0% best rank at top, with Top-100 ribbon) beeswarm-box percentiles
    with 3-of-18 strict subset highlighted, coupled to exact hypergeometric P(0)
    zero-hit calibration bars.
"""

from __future__ import annotations

import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from theme_v5 import (
    FAINT_GREY,
    FILL_GREY,
    INK,
    LINE_GREY,
    PAL,
    RISK_TINT,
    TEXT_SOFT,
    T_CLEAN,
    T_HARD,
    T_P0P1,
    VAL_TINT,
    clean_axes,
    export_v5,
    label_panels,
    lighten,
    new_figure,
    reference_line,
    shared_legend,
)
from nature_panels import state_bands

LOSO_AUTHOR_YEAR = {
    "ICRAFT_PMID32001516": "Singh 2020",
    "Lawson_PMID32968282": "Lawson 2020",
    "Feng_2024_PNAS_InVivo": "Feng 2024",
    "Hagel_2022_CART_PDAC": "Hagel 2023",
    "ICRAFT_PMID33589527": "Hou 2021",
    "Pech_2019_eLife_NK": "Pech 2019",
    "Sheffer_2021_NatGenet_NK": "Sheffer 2021",
    "ICRAFT_PMID29301958": "Pan 2018",
    "Freeman_PMID31509742": "Freeman 2019",
    "Dubrot_2022_NatImmunol": "Dubrot 2022",
    "ICRAFT_PMID28783722": "Patel 2017",
    "Zhang_2022_Nature_D10": "Zhang 2022",
    "Larson_2022_CART_SolidTumor": "Larson 2022",
    "Wang_2021_CancerDisc_CART": "Wang 2021",
    "ICRAFT_PMID31830245": "Dufva 2020",
    "ICRAFT_PMID35370290": "Yan 2022",
}

P0_AUTHOR_YEAR = {
    39592459: "Mikolajewicz 2024 (CT2A)",
    38091953: "Dufva 2023 (Blood NK)",
    37732732: "Herzfeldt 2023 (HCT116)",
    38355622: "Liu 2024 (H929)",
    40929270: "Liu 2025 (MB49)",
}


def _beeswarm_offsets(y_vals: np.ndarray, y_tol: float = 2.8, step: float = 0.046, max_dx: float = 0.22) -> np.ndarray:
    order = np.argsort(y_vals, kind="mergesort")
    placed_y: list[float] = []
    placed_x: list[float] = []
    candidates = [0.0]
    k = 1
    while k * step <= max_dx + 1e-9:
        candidates.extend([k * step, -k * step])
        k += 1
    offsets = np.zeros_like(y_vals, dtype=float)
    for idx in order:
        yi = float(y_vals[idx])
        chosen = 0.0
        for cand in candidates:
            if not any(abs(yi - py) < y_tol and abs(cand - px) < step * 0.92 for py, px in zip(placed_y, placed_x)):
                chosen = cand
                break
        placed_y.append(yi)
        placed_x.append(chosen)
        offsets[idx] = chosen
    return offsets


def make_fig5():
    fig, spec = new_figure("double", height_mm=116, preset="journal", constrained=True)
    outer = fig.add_gridspec(
        3, 2,
        height_ratios=[0.78, 1.32, 0.11],
        width_ratios=[1.12, 1.05],
    )

    # Panel a: Two-zone broken horizontal axis (-0.8..22.5% // 40..78%)
    gs_a = outer[0:2, 0].subgridspec(1, 2, width_ratios=[1.0, 0.34], wspace=0.05)
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[0, 1], sharey=ax_a1)

    # Panel b: Left 2-col raw rate matrix + Right zero-centered paired difference (+/- 1 SE)
    gs_b = outer[0, 1].subgridspec(1, 2, width_ratios=[0.46, 1.0], wspace=0.06)
    ax_b_mat = fig.add_subplot(gs_b[0, 0])
    ax_b = fig.add_subplot(gs_b[0, 1], sharey=ax_b_mat)

    # Panel c: Top timeline bar + Bottom (Left inverted-y percentile box/beeswarm + Right P(0) bar)
    gs_c = outer[1, 1].subgridspec(2, 2, height_ratios=[0.17, 1.0], width_ratios=[1.12, 0.62])
    ax_c_time = fig.add_subplot(gs_c[0, :])
    ax_c = fig.add_subplot(gs_c[1, 0])
    ax_c_p0 = fig.add_subplot(gs_c[1, 1])

    ax_leg = fig.add_subplot(outer[2, :])

    loso_al = (
        pd.read_csv(T_HARD / "loso_alarm_studies.csv")
        .assign(label=lambda d: d["study"].map(LOSO_AUTHOR_YEAR))
        .sort_values(["alarm", "non_alarm"], ascending=[False, False])
        .reset_index(drop=True)
    )
    p0_al = (
        pd.read_csv(T_HARD / "p0_alarm_studies.csv")
        .assign(label=lambda d: d["study"].map(P0_AUTHOR_YEAR))
        .sort_values(["alarm", "non_alarm"], ascending=[False, False])
        .reset_index(drop=True)
    )
    p0_raw = pd.read_csv(T_HARD / "p0_alarms.csv")
    p0_ev_by_stu = p0_raw[p0_raw.alarm.eq(True)].groupby("study").agg(ev=("events", "sum"), n=("n", "sum"))
    p0_blind_all = pd.read_csv(T_P0P1 / "p0_external_studies.csv")
    p0_blind = p0_blind_all[p0_blind_all["scope"] == "primary"].reset_index(drop=True)

    n_loso, n_p0 = len(loso_al), len(p0_al)

    # ==================================================================
    # PANEL A: Broken-Axis Per-Study Paired Reversal Dumbbell (16 LOSO + 5 P0)
    # ==================================================================
    labels_a = list(loso_al["label"]) + list(p0_al["label"])
    non_a = np.r_[100.0 * loso_al["non_alarm"].to_numpy(), 100.0 * p0_al["non_alarm"].to_numpy()]
    alm_a = np.r_[100.0 * loso_al["alarm"].to_numpy(), 100.0 * p0_al["alarm"].to_numpy()]
    ya = np.arange(len(labels_a), dtype=float)
    split_y = n_loso - 0.5
    ylim_hi, ylim_lo = len(labels_a) - 0.25, -0.80

    warm_conn = lighten(PAL["risk"], 0.38)
    for ax_sub in (ax_a1, ax_a2):
        state_bands(ax_sub, [(split_y, ylim_hi)], color=VAL_TINT, alpha=0.85, orient="y")
        reference_line(ax_sub, "hline", value=split_y, color=PAL["global"], lw=0.7, ls="--")
        for i in range(len(ya)):
            c_ln = warm_conn if alm_a[i] > non_a[i] + 1e-6 else FAINT_GREY
            ax_sub.plot([non_a[i], alm_a[i]], [ya[i], ya[i]], color=c_ln, lw=0.9, zorder=2)
        ax_sub.scatter(non_a, ya, s=15, color=LINE_GREY, edgecolors="white", linewidths=0.3, zorder=3,
                       label="Non-alarm sensitizers (Global ≤ −2)" if ax_sub is ax_a1 else "_nolegend_")
        ax_sub.scatter(alm_a, ya, s=18, color=PAL["risk"], marker="D", edgecolors="white", linewidths=0.3, zorder=4,
                       label="Bidirectional resistance alarm" if ax_sub is ax_a1 else "_nolegend_")

    reference_line(ax_a1, "vline", value=0.0, color=FAINT_GREY, lw=0.5, ls="-")
    ax_a1.set_xlim(-1.0, 22.2)
    ax_a1.set_xticks([0, 5, 10, 15, 20])
    ax_a1.set_yticks(ya)
    ax_a1.set_yticklabels(labels_a)
    ax_a1.set_ylim(ylim_hi, ylim_lo)
    ax_a1.set_xlabel(r"Reversal rate ($Z \geq +2$, %)")
    clean_axes(ax_a1, grid_axis="x")

    ax_a2.set_xlim(38.0, 78.0)
    ax_a2.set_xticks([45, 60, 75])
    ax_a2.tick_params(axis="y", left=False, labelleft=False)
    clean_axes(ax_a2, grid_axis="x")
    ax_a2.spines["left"].set_visible(False)

    # Diagonal axis-break marks (`//`) on bottom spines
    d_brk = 0.018
    ax_a1.plot((1 - d_brk, 1 + d_brk), (-d_brk, +d_brk), transform=ax_a1.transAxes, color=INK, clip_on=False, lw=0.7)
    ax_a2.plot((-d_brk * 2.6, +d_brk * 2.6), (-d_brk, +d_brk), transform=ax_a2.transAxes, color=INK, clip_on=False, lw=0.7)

    # Clean cohort zone labels & P0 alarm event counts in right open space of ax_a2
    ax_a2.text(76.5, 11.5, f"Internal LOSO\n(n = {n_loso})\n4.6% → 12.7%", ha="right", va="center",
               fontsize=5.6, color=TEXT_SOFT, linespacing=1.2)
    for idx_p, row_p in p0_al.iterrows():
        ev_r = p0_ev_by_stu.loc[row_p["study"]]
        ax_a2.text(76.5, n_loso + idx_p, f"{int(ev_r['ev'])}/{int(ev_r['n'])}", ha="right", va="center",
                   fontsize=5.5, color="#00695C")
    ax_a2.text(76.5, n_loso - 0.85, "P0 alarm rev.", ha="right", va="bottom", fontsize=5.3, color="#00695C", fontweight="bold")

    # ==================================================================
    # PANEL B: Raw Rate Mini-Matrix + Paired-Difference Forest (+/- 1 SE)
    # ==================================================================
    regimes_b = [
        (f"Internal LOSO (n={n_loso})", 100.0 * loso_al["non_alarm"].to_numpy(), 100.0 * loso_al["alarm"].to_numpy()),
        ("External P0 v3 (n=5)", 100.0 * p0_al["non_alarm"].to_numpy(), 100.0 * p0_al["alarm"].to_numpy()),
        ("Initial blind P0 (n=5)", 100.0 * p0_blind["other_rate"].to_numpy(), 100.0 * p0_blind["alarm_rate"].to_numpy()),
    ]
    yb = np.arange(len(regimes_b), dtype=float)

    # Left: 2-column raw rate mini-matrix (`04B` Wenzel style)
    ax_b_mat.set_xlim(-0.5, 1.5)
    ax_b_mat.set_ylim(2.55, -0.62)
    for i, (rlab, arr_n, arr_a) in enumerate(regimes_b):
        mn, ma = float(arr_n.mean()), float(arr_a.mean())
        fc_a = RISK_TINT if ma > mn + 2.0 else FILL_GREY
        ax_b_mat.add_patch(mpatches.Rectangle((-0.46, i - 0.34), 0.90, 0.68, facecolor=FILL_GREY, edgecolor="white", lw=0.5))
        ax_b_mat.add_patch(mpatches.Rectangle((0.54, i - 0.34), 0.90, 0.68, facecolor=fc_a, edgecolor="white", lw=0.5))
        ax_b_mat.text(-0.01, i, f"{mn:.1f}%", ha="center", va="center", fontsize=5.7, color=TEXT_SOFT)
        ax_b_mat.text(0.99, i, f"{ma:.1f}%", ha="center", va="center", fontsize=5.7,
                      fontweight="bold" if ma > mn + 2.0 else "normal",
                      color=PAL["risk"] if ma > mn + 2.0 else INK)

    ax_b_mat.set_yticks(yb)
    ax_b_mat.set_yticklabels([r[0] for r in regimes_b])
    ax_b_mat.set_xticks([0, 1])
    ax_b_mat.set_xticklabels(["No alarm", "Alarm"])
    ax_b_mat.xaxis.tick_top()
    ax_b_mat.tick_params(length=0, pad=2)
    for sp in ax_b_mat.spines.values():
        sp.set_visible(False)

    # Right: Paired difference (Alarm - Non-alarm, +/- 1 SE)
    state_bands(ax_b, [(0.5, 2.55)], color=VAL_TINT, alpha=0.75, orient="y")
    reference_line(ax_b, "vline", value=0.0, color=INK, lw=0.75, ls="--")
    for i, (_, arr_n, arr_a) in enumerate(regimes_b):
        diff = arr_a - arr_n
        md = float(diff.mean())
        sed = float(diff.std(ddof=1) / np.sqrt(diff.size))
        col_d = PAL["risk"] if i == 0 else "#00695C"
        ax_b.plot([md - sed, md + sed], [yb[i], yb[i]], color=col_d, lw=1.1, zorder=3)
        ax_b.scatter([md], [yb[i]], s=22, color=col_d, edgecolors="white", linewidths=0.35, zorder=4)
        txt_d = f"{md:+.1f} pp".replace("-", "−")
        ax_b.text(md + sed + 0.55, yb[i], txt_d, ha="left", va="center", fontsize=5.7, fontweight="bold", color=col_d)

    ax_b.set_xlim(-5.5, 18.8)
    ax_b.set_xticks([-5, 0, 5, 10, 15])
    ax_b.set_xlabel("Alarm − non-alarm (pp, ±1 SE)")
    ax_b.tick_params(axis="y", left=False, labelleft=False)
    clean_axes(ax_b, grid_axis="x")

    # ==================================================================
    # PANEL C: Timeline Strip + Inverted-Rank Replay + Hypergeometric P(0)
    # ==================================================================
    # Top timeline strip (`04C` Yao + `04D` Falaguera)
    ax_c_time.set_xlim(0, 100)
    ax_c_time.set_ylim(0, 10)
    ax_c_time.axis("off")
    ax_c_time.add_patch(mpatches.FancyBboxPatch((0.5, 1.5), 48.0, 7.2, boxstyle="round,pad=0.2,rounding_size=1.0",
                                                fc="#EEF2F8", ec=PAL["study"], lw=0.7))
    ax_c_time.text(24.5, 5.1, "≤2022 Freeze: 15 studies + 22Q4", ha="center", va="center", fontsize=5.6, fontweight="bold", color=PAL["study"])
    ax_c_time.annotate("", xy=(54.5, 5.1), xytext=(49.2, 5.1), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8, mutation_scale=6))
    ax_c_time.add_patch(mpatches.FancyBboxPatch((55.0, 1.5), 44.5, 7.2, boxstyle="round,pad=0.2,rounding_size=1.0",
                                                fc=VAL_TINT, ec=PAL["global"], lw=0.7))
    ax_c_time.text(77.25, 5.1, "2024+ New: n=18 (strict n=3)", ha="center", va="center", fontsize=5.6, fontweight="bold", color="#00695C")

    # Bottom-left: Inverted-y rank percentiles (0% = Top rank at TOP!)
    tr_null = pd.read_csv(T_CLEAN / "temporal_replay_null_audit.csv")
    tr_null_c = tr_null[tr_null.method == "Core"].set_index("stratum")
    tr_pct = pd.read_csv(T_CLEAN / "temporal_rank_percentiles.csv")
    tr_pct_c = tr_pct[tr_pct.method == "Core"]

    k_pre = "pre2023_已知早期阳性"
    k_new = "2024plus_新增收录(含早期文献共现,非纯新)"
    k_str = "2024plus_严格无早期检索信号"

    df_pre = tr_pct_c[tr_pct_c.stratum == k_pre].sort_values("percentile").reset_index(drop=True)
    df_new = tr_pct_c[tr_pct_c.stratum == k_new].sort_values("percentile").reset_index(drop=True)
    strict_genes = set(tr_pct_c[tr_pct_c.stratum == k_str]["gene"])

    # Highlight Top-100 discovery band near 0% at the TOP of the inverted axis
    ax_c.axhspan(-3.0, 2.2, color="#DCEEFB", alpha=0.85, zorder=0, lw=0)
    ax_c.text(1.48, -0.6, "Top-100 zone", ha="right", va="center", fontsize=5.3, color=PAL["core"], fontweight="bold")
    reference_line(ax_c, "hline", value=50.0, color=LINE_GREY, lw=0.65, ls="--")

    for idx_g, (sub_df, base_col) in enumerate([(df_pre, PAL["study"]), (df_new, PAL["global"])]):
        vals = sub_df["percentile"].to_numpy(dtype=float)
        q1, med, q3 = np.percentile(vals, [25, 50, 75])
        iqr = q3 - q1
        lo, hi = max(vals.min(), q1 - 1.5 * iqr), min(vals.max(), q3 + 1.5 * iqr)

        ax_c.vlines(idx_g, lo, hi, color=INK, lw=0.75, zorder=2)
        ax_c.bar(idx_g, q3 - q1, bottom=q1, width=0.38, facecolor="white", edgecolor=INK, lw=0.75, zorder=3)
        ax_c.hlines(med, idx_g - 0.19, idx_g + 0.19, color=base_col, lw=1.6, zorder=5)

        dx = _beeswarm_offsets(vals, y_tol=3.0, step=0.045, max_dx=0.20)
        xs = np.full(vals.size, float(idx_g)) + dx
        if idx_g == 0:
            ax_c.scatter(xs, vals, s=13, color=base_col, alpha=0.84, edgecolors="white", linewidths=0.25, zorder=4)
            ax_c.text(idx_g + 0.22, med, f"{med:.1f}%", ha="left", va="center", fontsize=5.6, fontweight="bold", color=base_col)
        else:
            is_str = sub_df["gene"].isin(strict_genes).to_numpy()
            ax_c.scatter(xs[~is_str], vals[~is_str], s=13, color=base_col, alpha=0.84, edgecolors="white", linewidths=0.25, zorder=4)
            ax_c.scatter(xs[is_str], vals[is_str], s=28, facecolor="white", edgecolor=PAL["model"], linewidths=1.3, zorder=6,
                         label="Strict subset (3 of 18)")
            ax_c.text(idx_g + 0.22, med, f"{med:.1f}%", ha="left", va="center", fontsize=5.6, fontweight="bold", color=base_col)

    ax_c.set_xticks([0, 1])
    ax_c.set_xticklabels(["Pre-2023\n(8/34 hits)", "2024+ new\n(0/18 hits)"])
    ax_c.set_xlim(-0.46, 1.58)
    ax_c.set_ylim(103.5, -6.0)  # Inverted: 0% best rank at TOP!
    ax_c.set_yticks([0, 25, 50, 75, 100])
    ax_c.set_ylabel("2022 rank pct. (0% = top)")
    ax_c.legend(
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.00),
        fontsize=5.4,
        handletextpad=0.25,
        borderaxespad=0.0,
    )
    clean_axes(ax_c, grid_axis="y")

    # Bottom-right: Exact hypergeometric random zero-hit probability P(0 in Top-100)
    p0_rows = [
        ("Pre-23\n(n=34)", 100.0 * float(tr_null_c.loc[k_pre, "random_prob_zero_hits"]), int(tr_null_c.loc[k_pre, "top100_hits"]), PAL["study"]),
        ("2024+\n(n=18)",  100.0 * float(tr_null_c.loc[k_new, "random_prob_zero_hits"]), int(tr_null_c.loc[k_new, "top100_hits"]), PAL["global"]),
        ("Strict\n(n=3)",  100.0 * float(tr_null_c.loc[k_str, "random_prob_zero_hits"]), int(tr_null_c.loc[k_str, "top100_hits"]), PAL["model"]),
    ]
    yp = np.arange(len(p0_rows))
    ax_c_p0.barh(yp, [r[1] for r in p0_rows], height=0.50, color=[r[3] for r in p0_rows], alpha=0.82, edgecolor="white", lw=0.3, zorder=3)
    for i, (_, pv, obs_v, _) in enumerate(p0_rows):
        ax_c_p0.text(pv - 4.0, yp[i], f"{pv:.1f}%\n(obs {obs_v})", ha="right", va="center",
                     fontsize=5.2, color="white", fontweight="bold", linespacing=1.08, zorder=4)
    ax_c_p0.set_yticks(yp)
    ax_c_p0.set_yticklabels([r[0] for r in p0_rows])
    ax_c_p0.invert_yaxis()
    ax_c_p0.set_xlim(0, 108)
    ax_c_p0.set_xticks([0, 50, 100])
    ax_c_p0.set_xlabel("Random P(0) (%)")
    clean_axes(ax_c_p0, grid_axis="x")

    hs_a, ls_a = ax_a1.get_legend_handles_labels()
    shared_legend(fig, handles=hs_a, labels=ls_a, ax=ax_leg, ncol=2, columnspacing=1.5)

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a1, ax_b_mat, ax_c_time])
    export_v5("Fig5", fig, spec)


if __name__ == "__main__":
    make_fig5()
