"""Figure 3 (180 x 126 mm, 1:1 double-column — Manuscript §2.2):
Front-loaded cross-study reproducibility, target-system heterogeneity, and decoupling
from weak genome-wide rank correlation under unified fold-wise scoring.

Panels:
  a (Hero): Multi-method continuous cutoff trajectories (K = 10..500) in external P0
    (Core, Global, RRA, R4_Core) + unified internal LOSO Core milestones.
  b: Individual external P0 study trajectories (K = 10..500) highlighting strong
    target-system responsiveness heterogeneity (HCT116, CT2A vs MB49, H929).
  c: Disjoint rank strata (1-25 vs 26-100) paired slopegraph across 16 internal LOSO
    studies (15/16) and 5 external P0 studies (4/5), using consistent validation teal.
  d-g: Fixed-order six-method benchmark small multiples (mean crossbar + named study
    symbols, NO opaque bars hiding points) contrasting Top-100 enrichment against
    near-zero genome-wide Spearman rho (0.004-0.078, mean 0.033).
"""

from __future__ import annotations

import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

from theme_v5 import (
    FAINT_GREY,
    INK,
    LINE_GREY,
    METHOD_COLORS,
    METHOD_ORDER,
    P0_STUDIES,
    PAL,
    TEXT_SOFT,
    T_HARD,
    VAL_TINT,
    clean_axes,
    export_v5,
    label_panels,
    new_figure,
    reference_line,
    shared_legend,
)
from nature_panels import state_bands


def make_fig3():
    fig, spec = new_figure("double", height_mm=130, preset="journal", constrained=True)
    outer = fig.add_gridspec(3, 1, height_ratios=[1.16, 0.92, 0.14])
    gs_top = outer[0].subgridspec(1, 3, width_ratios=[1.25, 1.02, 0.98], wspace=0.07)
    gs_bot = outer[1].subgridspec(1, 4, wspace=0.14)

    ax_a = fig.add_subplot(gs_top[0, 0])
    ax_b = fig.add_subplot(gs_top[0, 1])
    ax_c = fig.add_subplot(gs_top[0, 2])
    axes_m = [fig.add_subplot(gs_bot[0, j]) for j in range(4)]
    ax_leg = fig.add_subplot(outer[2])

    p0_mean = pd.read_csv(T_HARD / "p0_mean.csv")
    p0_stu = pd.read_csv(T_HARD / "p0_studies.csv")
    loso_mean = pd.read_csv(T_HARD / "loso_mean.csv")
    loso_stu = pd.read_csv(T_HARD / "loso_studies.csv")
    p0_rho = pd.read_csv(T_HARD / "p0_full_rank_study.csv")

    stu_lookup = {sid: (sname, scol, smk, sls) for sid, sname, scol, smk, sls in P0_STUDIES}

    # ==================================================================
    # PANEL A: Multi-Method Continuous K = 10..500 Decay + LOSO Milestones
    # ==================================================================
    state_bands(ax_a, [(10, 25)], color=PAL["global"], alpha=0.13, orient="x")
    ax_a.text(28.0, 50.2, "← Top-25", ha="left", va="top", fontsize=5.7, color=PAL["global"], fontweight="bold")

    m_trajs = [
        ("Core",    PAL["core"],   "-",  1.45, 5, "Core (P0 mean)"),
        ("Global",  PAL["global"], "--", 1.15, 4, "Global (P0 mean)"),
        ("RRA",     PAL["risk"],   "-.", 1.05, 4, "RRA (P0 mean)"),
        ("R4_Core", PAL["muted"],  ":",  1.00, 3, "R4_Core (P0 mean)"),
    ]
    for m_key, m_col, m_ls, m_lw, m_zo, m_lbl in m_trajs:
        sub = p0_mean[p0_mean.method == m_key].sort_values("k")
        ax_a.plot(sub.k, 100.0 * sub.planned, color=m_col, ls=m_ls, lw=m_lw, zorder=m_zo, label=m_lbl)

    # Internal LOSO Core milestones (K = 10, 25, 50, 100, 200, 500)
    loso_c = loso_mean[loso_mean.method == "Core"].sort_values("k")
    ax_a.plot(
        loso_c.k,
        100.0 * loso_c.planned,
        color=PAL["study"],
        ls="-",
        lw=0.95,
        marker="o",
        ms=2.8,
        markerfacecolor="white",
        markeredgewidth=0.8,
        zorder=4,
        label="Core (LOSO 16-study)",
    )

    bg_p0 = 100.0 * float(p0_mean.loc[p0_mean.method == "Core", "library_net"].iloc[0])
    reference_line(ax_a, "hline", value=bg_p0, color=LINE_GREY, lw=0.65, ls="--")
    ax_a.text(492, bg_p0 + 1.2, f"Library bg ({bg_p0:.1f}%)", ha="right", va="bottom", fontsize=5.6, color=TEXT_SOFT)

    # Clean non-crossing milestone annotations for Core
    core_m = p0_mean[p0_mean.method == "Core"].set_index("k")
    for km, dx_t, dy_t in [(10, 24, 3.0), (25, 38, 4.8), (100, 38, 5.5)]:
        yv = 100.0 * float(core_m.loc[km, "planned"])
        ax_a.scatter([km], [yv], s=14, color=PAL["core"], edgecolors="white", linewidths=0.3, zorder=6)
        ax_a.annotate(
            f"K={km}: {yv:.1f}%",
            xy=(km, yv),
            xytext=(km + dx_t, yv + dy_t),
            fontsize=5.8,
            color=INK,
            arrowprops=dict(arrowstyle="-", lw=0.45, color=LINE_GREY, shrinkA=1, shrinkB=2),
        )

    ax_a.set_xlim(10, 500)
    ax_a.set_ylim(-2.5, 52.0)
    ax_a.set_xlabel("Candidate rank cutoff (Top K)")
    ax_a.set_ylabel("Planned net hit rate (%)")
    clean_axes(ax_a, grid_axis="y")

    # ==================================================================
    # PANEL B: Per-Study External P0 Core Trajectories (K = 10..500)
    # ==================================================================
    state_bands(ax_b, [(10, 25)], color=PAL["global"], alpha=0.13, orient="x")
    for sid, sname, scol, smk, sls in P0_STUDIES:
        sub = p0_stu[(p0_stu.method == "Core") & (p0_stu.study == sid)].sort_values("k")
        ax_b.plot(sub.k, 100.0 * sub.planned, color=scol, ls=sls, lw=1.05, zorder=3, label=sname)
        # Place study symbol at K = 25 and K = 100 for instant cross-panel matching
        k_marks = sub[sub.k.isin([25, 100, 300])]
        ax_b.scatter(k_marks.k, 100.0 * k_marks.planned, s=14, color=scol, marker=smk,
                     edgecolors="white", linewidths=0.25, zorder=4)

    reference_line(ax_b, "zero", color=LINE_GREY, lw=0.6)
    ax_b.set_xlim(10, 500)
    ax_b.set_ylim(-5.0, 90.0)
    ax_b.set_yticks([0, 30, 60, 90])
    ax_b.set_xlabel("Candidate rank cutoff (Top K)")
    ax_b.set_ylabel("Per-study Core net hit (%)")
    clean_axes(ax_b, grid_axis="y")

    # ==================================================================
    # PANEL C: Disjoint Rank Strata (1-25 vs 26-100) Paired Slopegraph
    # ==================================================================
    l25 = loso_stu[(loso_stu.method == "Core") & (loso_stu.k == 25)].set_index("study")
    l100 = loso_stu[(loso_stu.method == "Core") & (loso_stu.k == 100)].set_index("study")
    l_hi = 100.0 * l25.planned
    l_lo = 100.0 * ((l100.hits - l100.reverse) - (l25.hits - l25.reverse)) / 75.0

    p25 = p0_stu[(p0_stu.method == "Core") & (p0_stu.k == 25)].set_index("study")
    p100 = p0_stu[(p0_stu.method == "Core") & (p0_stu.k == 100)].set_index("study")
    p_hi = 100.0 * p25.planned
    p_lo = 100.0 * ((p100.hits - p100.reverse) - (p25.hits - p25.reverse)) / 75.0

    xc = [0.0, 0.85, 2.10, 2.95]
    state_bands(ax_c, [(1.48, 3.55)], color=VAL_TINT, alpha=0.85, orient="x")
    reference_line(ax_c, "zero", color=LINE_GREY, lw=0.6)

    for s in l_hi.index:
        ax_c.plot([xc[0], xc[1]], [l_hi[s], l_lo[s]], color=FAINT_GREY, lw=0.6, alpha=0.72, zorder=2)
        ax_c.scatter([xc[0], xc[1]], [l_hi[s], l_lo[s]], color=PAL["study"], s=9, alpha=0.55, edgecolors="none", zorder=3)

    for s in p_hi.index:
        _, scol, smk, _ = stu_lookup[s]
        ax_c.plot([xc[2], xc[3]], [p_hi[s], p_lo[s]], color=scol, lw=0.85, alpha=0.85, zorder=3)
        ax_c.scatter([xc[2], xc[3]], [p_hi[s], p_lo[s]], color=scol, marker=smk, s=15,
                     edgecolors="white", linewidths=0.28, zorder=4)

    # Study-equal mean slope & crossbars (INK for LOSO, validation TEAL for P0 — zero red misuse!)
    for (x0, x1), m0, m1, mcol in [
        ((xc[0], xc[1]), float(l_hi.mean()), float(l_lo.mean()), INK),
        ((xc[2], xc[3]), float(p_hi.mean()), float(p_lo.mean()), "#00695C"),
    ]:
        ax_c.plot([x0, x1], [m0, m1], color=mcol, lw=1.45, zorder=5)
        ax_c.hlines([m0, m1], [x0 - 0.16, x1 - 0.16], [x0 + 0.16, x1 + 0.16], color=mcol, lw=1.7, zorder=6)
        ax_c.text(x0 - 0.18, m0, f"{m0:.1f}", ha="right", va="center", fontsize=5.8, fontweight="bold", color=mcol)
        ax_c.text(x1 + 0.18, m1, f"{m1:.1f}", ha="left", va="center", fontsize=5.8, fontweight="bold", color=mcol)

    ax_c.text(0.425, 86.0, "LOSO (15/16)\n+19.5 pp", ha="center", va="top", fontsize=5.7, color=INK, linespacing=1.15)
    ax_c.text(2.525, 86.0, "P0 (4/5)\n+18.6 pp", ha="center", va="top", fontsize=5.7, color="#00695C", fontweight="bold", linespacing=1.15)

    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(["1–25", "26–100", "1–25", "26–100"])
    ax_c.set_xlim(-0.66, 3.56)
    ax_c.set_ylim(-14.0, 90.0)
    ax_c.set_yticks([0, 30, 60, 90])
    ax_c.set_xlabel("Disjoint rank stratum")
    ax_c.set_ylabel("Planned net hit rate (%)")
    clean_axes(ax_c, grid_axis="y")

    # ==================================================================
    # PANELS D-G: Four-Metric Benchmark Small Multiples (Crossbar + Study Symbols)
    # ==================================================================
    short_m = ["Core", "Global", "Tail", "RRA", "R4_C", "R4"]
    xm = np.arange(len(METHOD_ORDER))
    l100_m = loso_mean[loso_mean.k == 100].set_index("method").loc[METHOD_ORDER]
    p100_m = p0_mean[p0_mean.k == 100].set_index("method").loc[METHOD_ORDER]
    rho_mean = p0_rho.groupby("method")["rho_rank_z"].mean().loc[METHOD_ORDER]

    panels_cfg = [
        (axes_m[0], 100.0 * l100_m["planned"].to_numpy(), loso_stu[loso_stu.k == 100], "planned", 100.0,
         "LOSO Top-100 planned (%)", (-9, 34), False),
        (axes_m[1], 100.0 * p100_m["excess"].to_numpy(), p0_stu[p0_stu.k == 100], "excess", 100.0,
         "P0 library-excess (pp)", (-6, 74), True),
        (axes_m[2], 100.0 * p100_m["measured"].to_numpy(), p0_stu[p0_stu.k == 100], "measured", 100.0,
         "P0 Top-100 measured (%)", (-5, 78), True),
        (axes_m[3], rho_mean.to_numpy(), p0_rho, "rho_rank_z", 1.0,
         r"P0 genome-wide $\rho$", (-0.015, 0.115), True),
    ]

    rng = np.random.default_rng(2026)
    p0_x_offsets = {37732732: -0.16, 39592459: -0.08, 38091953: 0.0, 40929270: 0.08, 38355622: 0.16}

    for idx_p, (ax_j, mean_vals, stu_df, col_k, mult, ylab, ylim_j, is_p0) in enumerate(panels_cfg):
        reference_line(ax_j, "zero", color=LINE_GREY, lw=0.55)
        for idx_m, m_key in enumerate(METHOD_ORDER):
            m_col = METHOD_COLORS[m_key]
            mv = float(mean_vals[idx_m])
            # Quiet tinted stem from 0 to mean + bold horizontal mean crossbar
            ax_j.bar(idx_m, mv, width=0.52, color=m_col, alpha=0.18, edgecolor="none", zorder=1)
            ax_j.hlines(mv, idx_m - 0.27, idx_m + 0.27, color=m_col, lw=1.65, zorder=5)

            sub_m = stu_df[stu_df.method == m_key]
            if not is_p0:
                pts = mult * sub_m[col_k].to_numpy()
                jit = rng.uniform(-0.15, 0.15, size=pts.size)
                ax_j.scatter(np.full(pts.size, idx_m) + jit, pts, s=9, color=PAL["study"],
                             alpha=0.58, edgecolors="none", zorder=3)
            else:
                for row_s in sub_m.itertuples():
                    sid = int(row_s.study)
                    _, scol, smk, _ = stu_lookup[sid]
                    yv = mult * float(getattr(row_s, col_k))
                    ax_j.scatter([idx_m + p0_x_offsets[sid]], [yv], s=14, color=scol, marker=smk,
                                 edgecolors="white", linewidths=0.25, zorder=4)

        if idx_p == 3:
            ax_j.text(0.05, 0.94, "Core: 0.004–0.078\n(mean = 0.033)", transform=ax_j.transAxes,
                      ha="left", va="top", fontsize=5.6, color=TEXT_SOFT, linespacing=1.18)

        ax_j.set_xticks(xm)
        ax_j.set_xticklabels(short_m, rotation=30, ha="right")
        ax_j.set_ylim(*ylim_j)
        ax_j.set_ylabel(ylab)
        ax_j.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4))
        clean_axes(ax_j, grid_axis="y")

    # Unified 2-row bottom legend combining Method trajectories (Panel a) & P0 Study symbols (Panels b,c,e-g)
    hs_a, ls_a = ax_a.get_legend_handles_labels()
    hs_b, ls_b = ax_b.get_legend_handles_labels()
    shared_legend(
        fig,
        handles=hs_a + hs_b,
        labels=ls_a + ls_b,
        ax=ax_leg,
        ncol=5,
        columnspacing=0.95,
        handletextpad=0.35,
    )

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.11, w_pad=0.04, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a, ax_b, ax_c, *axes_m])
    export_v5("Fig3", fig, spec)


if __name__ == "__main__":
    make_fig3()
