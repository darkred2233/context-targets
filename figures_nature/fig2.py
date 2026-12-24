"""Figure 2 (180 x 110 mm, 1:1 double-column):
Front-loaded cross-study reproducibility, coupled stratum distribution, and
four-metric method comparison across fixed category order.

Composition:
  * Top row (`composition.md` Template 10 — Trajectory + coupled shared-y endpoint):
    Panel `a` plots continuous rank-cutoff decay (K = 10..500) across external P0;
    Panel `b` shares the y-axis with tight coupling to unpack disjoint rank strata
    (1-25 vs 26-100) across all 16 unified LOSO folds and 5 external P0 studies.
  * Bottom row (`composition.md` Template 9 — Metric matrix small multiples):
    Panels `c-f` compare all six rankers in ONE fixed order (`METHOD_ORDER`) across
    four distinct evaluation scales with per-study observations overlaid.
"""

from __future__ import annotations
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

from nature_style import (
    new_figure,
    clean_axes,
    label_panels,
    shared_legend,
    reference_line,
)
from nature_panels import state_bands
from theme_ct import (
    CT,
    INK,
    TEXT_SOFT,
    LINE_GREY,
    FAINT_GREY,
    METHOD_ORDER,
    T_HARD,
    export_1to1,
)


def make_fig2():
    fig, spec = new_figure("double", height_mm=115, preset="journal", constrained=True)
    outer = fig.add_gridspec(3, 1, height_ratios=[1.18, 0.92, 0.12])
    gs_top = outer[0].subgridspec(1, 2, width_ratios=[1.38, 1.0], wspace=0.04)
    gs_bot = outer[1].subgridspec(1, 4, wspace=0.14)

    ax_a = fig.add_subplot(gs_top[0, 0])
    ax_b = fig.add_subplot(gs_top[0, 1], sharey=ax_a)
    axes_m = [fig.add_subplot(gs_bot[0, j]) for j in range(4)]
    ax_leg = fig.add_subplot(outer[2])

    p0_mean = pd.read_csv(T_HARD / "p0_mean.csv")
    p0_stu = pd.read_csv(T_HARD / "p0_studies.csv")
    loso_mean = pd.read_csv(T_HARD / "loso_mean.csv")
    loso_stu = pd.read_csv(T_HARD / "loso_studies.csv")
    p0_rho = pd.read_csv(T_HARD / "p0_full_rank_study.csv")

    stu_cfg = [
        (37732732, "HCT116 (CTL)", CT["context"], "-"),
        (39592459, "CT2A (in vivo)", CT["teal"], "-"),
        (38091953, "Blood NK (5 models)", CT["amber"], "--"),
        (40929270, "MB49 (CTL)", CT["model"], "-."),
        (38355622, "H929 (CAR-T)", CT["study"], ":"),
    ]
    stu_col = {sid: col for sid, _, col, _ in stu_cfg}

    # ------------------------------------------------------------------
    # Panel a (Hero): Continuous K = 10..500 decay curve in external P0
    # ------------------------------------------------------------------
    state_bands(ax_a, [(10, 25)], color=CT["teal"], alpha=0.14, orient="x", label="Top-25 zone")
    core_m = p0_mean[p0_mean.method == "Core"].sort_values("k")

    # Interquartile band across the 5 external studies at each K (`Template 10`)
    piv_k = p0_stu[p0_stu.method == "Core"].pivot(index="k", columns="study", values="planned").loc[core_m.k]
    q25 = 100 * piv_k.quantile(0.25, axis=1).to_numpy()
    q75 = 100 * piv_k.quantile(0.75, axis=1).to_numpy()
    ax_a.fill_between(core_m.k, q25, q75, color=CT["context"], alpha=0.10, lw=0, zorder=1)

    for sid, sname, scol, sls in stu_cfg:
        sub = p0_stu[(p0_stu.method == "Core") & (p0_stu.study == sid)].sort_values("k")
        ax_a.plot(sub.k, 100 * sub.planned, color=scol, ls=sls, lw=0.85, alpha=0.82, zorder=3, label=sname)
    ax_a.plot(core_m.k, 100 * core_m.planned, color=INK, lw=1.6, zorder=5, label="P0 5-study mean")
    reference_line(ax_a, "hline", value=100 * float(core_m["library_net"].iloc[0]), color=LINE_GREY, lw=0.6)

    for km, (tx, ty) in [(10, (140, 74)), (25, (182, 58)), (100, (232, 42))]:
        yv = 100 * float(core_m.loc[core_m.k == km, "planned"].iloc[0])
        ax_a.scatter([km], [yv], color=INK, s=14, zorder=6)
        ax_a.annotate(
            f"K={km}: {yv:.1f}%",
            xy=(km, yv),
            xytext=(tx, ty),
            fontsize=spec.tick,
            color=TEXT_SOFT,
            arrowprops=dict(arrowstyle="-", lw=0.45, color=LINE_GREY),
        )

    ax_a.set_xlim(10, 500)
    ax_a.set_ylim(-4, 90)
    ax_a.set_xlabel("Candidate rank cutoff (Top K)")
    ax_a.set_ylabel("Planned net hit rate (%)")
    clean_axes(ax_a, grid_axis="y")

    # ------------------------------------------------------------------
    # Panel b (Coupled shared-y): Disjoint rank strata across 16 LOSO & 5 P0
    # ------------------------------------------------------------------
    l25 = loso_stu[(loso_stu.method == "Core") & (loso_stu.k == 25)].set_index("study")
    l100 = loso_stu[(loso_stu.method == "Core") & (loso_stu.k == 100)].set_index("study")
    l_hi = 100 * l25.planned
    l_lo = 100 * ((l100.hits - l100.reverse) - (l25.hits - l25.reverse)) / 75.0

    p25 = p0_stu[(p0_stu.method == "Core") & (p0_stu.k == 25)].set_index("study")
    p100 = p0_stu[(p0_stu.method == "Core") & (p0_stu.k == 100)].set_index("study")
    p_hi = 100 * p25.planned
    p_lo = 100 * ((p100.hits - p100.reverse) - (p25.hits - p25.reverse)) / 75.0

    xb = [0.0, 0.85, 2.05, 2.90]
    for s in l_hi.index:
        ax_b.plot([xb[0], xb[1]], [l_hi[s], l_lo[s]], color=FAINT_GREY, lw=0.6, alpha=0.65, zorder=2)
        ax_b.scatter([xb[0], xb[1]], [l_hi[s], l_lo[s]], color=CT["study"], s=9, alpha=0.55, edgecolors="none", zorder=3)
    for s in p_hi.index:
        ax_b.plot([xb[2], xb[3]], [p_hi[s], p_lo[s]], color=stu_col[s], lw=0.85, alpha=0.82, zorder=3)
        ax_b.scatter([xb[2], xb[3]], [p_hi[s], p_lo[s]], color=stu_col[s], s=16, edgecolors="white", linewidths=0.3, zorder=4)

    for (x0, x1), m0, m1, mcol in [
        ((xb[0], xb[1]), l_hi.mean(), l_lo.mean(), INK),
        ((xb[2], xb[3]), p_hi.mean(), p_lo.mean(), CT["risk"]),
    ]:
        ax_b.plot([x0, x1], [m0, m1], color=mcol, lw=1.5, zorder=5)
        ax_b.hlines([m0, m1], [x0 - 0.16, x1 - 0.16], [x0 + 0.16, x1 + 0.16], color=mcol, lw=1.8, zorder=6)
        ax_b.text(x0 - 0.18, m0, f"{m0:.1f}", ha="right", va="center", fontsize=spec.tick, color=mcol)
        ax_b.text(x1 + 0.18, m1, f"{m1:.1f}", ha="left", va="center", fontsize=spec.tick, color=mcol)

    ax_b.text(0.425, 85, "LOSO (15/16)", ha="center", va="top", fontsize=spec.tick, color=INK)
    ax_b.text(2.475, 85, "P0 (4/5)", ha="center", va="top", fontsize=spec.tick, color=CT["risk"])
    reference_line(ax_b, "zero", lw=0.6)
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(["1–25", "26–100", "1–25", "26–100"])
    ax_b.set_xlim(-0.62, 3.52)
    ax_b.set_xlabel("Disjoint rank stratum")
    ax_b.tick_params(labelleft=False)
    clean_axes(ax_b, grid_axis="y")

    # ------------------------------------------------------------------
    # Panels c-f (`Template 9` Metric matrix small multiples, fixed METHOD_ORDER)
    # ------------------------------------------------------------------
    short_m = ["Core", "Global", "Tail", "RRA", "R4_C", "R4"]
    xm = np.arange(len(METHOD_ORDER))
    m_colors = [CT["context"], CT["teal"], CT["teal"], CT["risk"], LINE_GREY, LINE_GREY]

    l100_m = loso_mean[loso_mean.k == 100].set_index("method").loc[METHOD_ORDER]
    p100_m = p0_mean[p0_mean.k == 100].set_index("method").loc[METHOD_ORDER]
    rho_mean = p0_rho.groupby("method")["rho_rank_z"].mean().loc[METHOD_ORDER]

    panels_cfg = [
        (
            axes_m[0],
            100 * l100_m["planned"].to_numpy(),
            loso_stu[loso_stu.k == 100],
            "planned",
            100.0,
            "LOSO Top-100 planned (%)",
            (-8, 66),
        ),
        (
            axes_m[1],
            100 * p100_m["excess"].to_numpy(),
            p0_stu[p0_stu.k == 100],
            "excess",
            100.0,
            "P0 library-excess (pp)",
            (-4, 72),
        ),
        (
            axes_m[2],
            100 * p100_m["measured"].to_numpy(),
            p0_stu[p0_stu.k == 100],
            "measured",
            100.0,
            "P0 Top-100 measured (%)",
            (-4, 78),
        ),
        (
            axes_m[3],
            rho_mean.to_numpy(),
            p0_rho,
            "rho_rank_z",
            1.0,
            r"P0 full-rank Spearman $\rho$",
            (-0.02, 0.12),
        ),
    ]

    rng = np.random.default_rng(42)
    for ax_j, mean_vals, stu_df, col_k, mult, ylab, ylim_j in panels_cfg:
        ax_j.bar(xm, mean_vals, width=0.58, color=m_colors, alpha=0.82, edgecolor="white", lw=0.3, zorder=2)
        for idx_m, m_key in enumerate(METHOD_ORDER):
            pts = mult * stu_df[stu_df.method == m_key][col_k].to_numpy()
            jit = rng.uniform(-0.14, 0.14, size=pts.size)
            ax_j.scatter(
                np.full(pts.size, idx_m) + jit,
                pts,
                s=8,
                color=INK,
                alpha=0.55,
                edgecolors="none",
                zorder=4,
            )
        reference_line(ax_j, "zero", lw=0.55)
        ax_j.set_xticks(xm)
        ax_j.set_xticklabels(short_m, rotation=32, ha="right")
        ax_j.set_ylim(*ylim_j)
        ax_j.set_ylabel(ylab)
        ax_j.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4))
        clean_axes(ax_j, grid_axis="y")

    hs_a, ls_a = ax_a.get_legend_handles_labels()
    shared_legend(fig, handles=hs_a, labels=ls_a, ax=ax_leg, ncol=4)

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.09, w_pad=0.04, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a, ax_b, *axes_m])
    export_1to1("Fig2", fig, spec)


if __name__ == "__main__":
    make_fig2()
