"""Figure 1 (180 x 108 mm, 1:1 double-column):
Experimental design curation, REML variance ladder, species-context composition,
inter-context correlation matrix, and within-model reversal elimination.

Composition: Hero design dot-ladder (`composition.md` Template 8) + species
stacked composition (`stacked_bars`, `total=True`) + lower-triangle 6x6
correlation matrix (`matrix_panel`, `vcenter=0`) + paired curation shift.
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
    diverging_cmap,
    lighten,
)
from nature_panels import stacked_bars, matrix_panel, headroom
from theme_ct import (
    CT,
    INK,
    TEXT_SOFT,
    LINE_GREY,
    FAINT_GREY,
    T_CLEAN,
    T_CHER,
    T_HARD,
    export_1to1,
)


def make_fig1():
    fig, spec = new_figure("double", height_mm=108, preset="journal", constrained=True)
    gs = fig.add_gridspec(
        3, 2,
        height_ratios=[1.05, 1.08, 0.12],
        width_ratios=[1.28, 1.0],
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])
    ax_leg = fig.add_subplot(gs[2, :])

    # ------------------------------------------------------------------
    # Panel a (Hero): Design-sensitivity dot ladder (`composition.md` §8)
    # ------------------------------------------------------------------
    d1 = pd.read_csv(T_CLEAN / "d1_variance_parental_vs_mixed.csv", index_col="component")
    vh = pd.read_csv(T_HARD / "variance.csv").set_index("design")
    sc = pd.read_csv(T_CHER / "sensitivity_37_vs_53_comparison.csv")
    v53 = sc[(sc.section == "D1") & (sc.group == "fixed_37_complete")].set_index("metric")["v3_plus_cheruiyot_53arms"]

    # Ordered from smallest to largest immune-context variance share (`composition.md` §8: sort by effect)
    rows_a = [
        ("Cleaned + shared NSG (45a)", 100 * d1.loc["VC_context", "clean_parental_45arms_active_3374"], 100 * d1.loc["VC_model", "clean_parental_45arms_active_3374"], 100 * d1.loc["VC_study", "clean_parental_45arms_active_3374"]),
        ("Uncleaned mixed (47a)",      100 * d1.loc["VC_context", "original_mixed_3415"],               100 * d1.loc["VC_model", "original_mixed_3415"],               100 * d1.loc["VC_study", "original_mixed_3415"]),
        ("Primary 6-context (37a)",    100 * vh.loc["all", "VC_context"],                               100 * vh.loc["all", "VC_model"],                               100 * vh.loc["all", "VC_study"]),
        ("Expanded 6-context (53a)",   100 * float(v53["VC_context"]),                                  100 * float(v53["VC_model"]),                                  100 * float(v53["VC_study"])),
        ("Murine-only fixed (22a)",    100 * vh.loc["mouse_fixed", "VC_context"],                       100 * vh.loc["mouse_fixed", "VC_model"],                       100 * vh.loc["mouse_fixed", "VC_study"]),
        ("Murine-only active (22a)",   100 * vh.loc["mouse_reselected", "VC_context"],                  100 * vh.loc["mouse_reselected", "VC_model"],                  100 * vh.loc["mouse_reselected", "VC_study"]),
    ]
    labels_a = [r[0] for r in rows_a]
    v_ctx = np.array([r[1] for r in rows_a])
    v_mod = np.array([r[2] for r in rows_a])
    v_stu = np.array([r[3] for r in rows_a])
    ya = np.arange(len(rows_a))

    # Full-system (primary 37-arm context = 5.26%) vertical reference line
    reference_line(ax_a, "vline", value=v_ctx[2], color=CT["context"], lw=0.75)
    for i in range(len(ya)):
        lo_i = min(v_ctx[i], v_mod[i], v_stu[i])
        hi_i = max(v_ctx[i], v_mod[i], v_stu[i])
        ax_a.plot([lo_i, hi_i], [ya[i], ya[i]], color=FAINT_GREY, lw=0.8, zorder=2)

    ax_a.scatter(v_stu, ya, s=18, marker="^", facecolor="white", edgecolor=LINE_GREY, linewidths=0.8, zorder=3, label="Study batch (REML)")
    ax_a.scatter(v_mod, ya, s=18, marker="s", color=CT["model"], edgecolors="white", linewidths=0.3, zorder=4, label="Cell model (REML)")
    ax_a.scatter(v_ctx, ya, s=24, marker="o", color=CT["context"], edgecolors="white", linewidths=0.3, zorder=5, label="Immune context (REML)")

    for i, cv in enumerate(v_ctx):
        dx = -0.45 if (abs(cv - v_mod[i]) < 1.2 and cv < v_mod[i]) else 0.45
        ha = "right" if dx < 0 else "left"
        if i == 0:
            dx, ha = 0.45, "left"
        ax_a.text(cv + dx, ya[i] - 0.22, f"{cv:.1f}%", fontsize=spec.tick, ha=ha, va="center", color=CT["context"])

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(labels_a)
    ax_a.invert_yaxis()
    ax_a.set_xlim(-0.8, 19.8)
    ax_a.set_xlabel("Variance component (% of total variance)")
    ax_a.xaxis.set_major_locator(ticker.MaxNLocator(nbins=5))
    clean_axes(ax_a, grid_axis="x")

    # ------------------------------------------------------------------
    # Panel b: Species-by-context arm composition (`stacked_bars`, `total=True`)
    # ------------------------------------------------------------------
    arms = pd.read_csv(T_CLEAN / "parental_arms.csv")
    ctx_order = [
        "CTL_Coculture",
        "CAR-T_Coculture",
        "NK_Coculture",
        "InVivo_WT_Immune",
        "Cytokine_IFNg",
        "Cytokine_TNFa",
    ]
    ctx_short = ["CTL", "CAR-T", "NK", "In vivo", r"IFN$\gamma$", r"TNF$\alpha$"]
    arms37 = arms[arms.context.isin(ctx_order)]
    m_base = [int(((arms37.context == c) & (arms37.species == "Mus_musculus")).sum()) for c in ctx_order]
    h_base = [int(((arms37.context == c) & (arms37.species == "Homo_sapiens")).sum()) for c in ctx_order]
    m_add = [0, 0, 0, 0, 8, 8]

    xb = np.arange(len(ctx_order))
    tots_b = stacked_bars(
        ax_b,
        xb,
        {
            "Murine (37a)": m_base,
            "Human (37a)": h_base,
            "+Cheruiyot murine (+16a)": m_add,
        },
        colors=[CT["study"], CT["teal"], lighten(CT["context"], 0.48)],
        width=0.62,
        total=True,
        total_color=INK,
        value_labels=None,
    )
    for xi, tv in zip(xb, tots_b):
        ax_b.annotate(
            f"{int(tv)}",
            (xi, tv),
            xytext=(0, 4.5),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=spec.tick,
            color=TEXT_SOFT,
        )
    headroom(ax_b, tots_b, frac=0.24)
    ax_b.set_xticklabels(ctx_short, rotation=26, ha="right")
    ax_b.set_ylabel("Experimental arms (count)")
    clean_axes(ax_b, grid_axis="y")

    # ------------------------------------------------------------------
    # Panel c: Lower-triangle 6x6 correlation matrix (`matrix_panel`, `vcenter=0`)
    # ------------------------------------------------------------------
    disc = pd.read_csv(T_CLEAN / "discover_clean_parental.csv", index_col="gene")
    mat_cols = [
        "CTL_Coculture",
        "NK_Coculture",
        "CAR-T_Coculture",
        "Cytokine_IFNg",
        "Cytokine_TNFa",
        "InVivo_WT_Immune",
    ]
    mat_labs = ["CTL", "NK", "CAR-T", r"IFN$\gamma$", r"TNF$\alpha$", "In vivo"]
    act = disc[
        (disc["depmap_2d_chronos_med"] > -0.6)
        & ((disc["Best_Context_Z"] <= -2.5) | (disc["Worst_Context_Z"] >= 2.5))
    ].dropna(subset=mat_cols)[mat_cols]
    corr = act.corr(method="spearman").to_numpy()

    cmap_div = diverging_cmap()
    mesh = matrix_panel(
        ax_c,
        corr,
        labels=mat_labs,
        cmap=cmap_div,
        vcenter=0.0,
        vlim=(-0.45, 0.45),
        triangle="lower",
        annotate=True,
        fmt="{:.2f}",
    )
    cb = fig.colorbar(mesh, ax=ax_c, orientation="vertical", fraction=0.042, pad=0.03, aspect=22, ticks=[-0.4, -0.2, 0.0, 0.2, 0.4])
    cb.set_label(r"Spearman $\rho$ ($n = 1,462$)", fontsize=spec.tick)
    cb.ax.tick_params(labelsize=spec.tick, length=2, width=0.5)

    # ------------------------------------------------------------------
    # Panel d: Curation effect on reversals, A1/A2 flips & 6-context coverage
    # ------------------------------------------------------------------
    audit = pd.read_csv(T_CLEAN / "parental_vs_mixed_audit.csv").set_index("metric")
    items_d = [
        (r"RenCa CTL$\rightarrow$IFN$\gamma$ rev.", 10.0, 1.0, "10 → 1"),
        (r"RenCa CTL$\rightarrow$TNF$\alpha$ rev.", 10.0, 3.0, "10 → 3"),
        ("6-ctx flips (÷10)", 13.5, 11.2, "135 → 112"),
        ("Core Top-100 6-ctx", 77.0, 98.0, "77 → 98"),
    ]
    yd = np.arange(len(items_d))
    pre_d = np.array([it[1] for it in items_d])
    cur_d = np.array([it[2] for it in items_d])

    for i in range(len(yd)):
        ax_d.plot([pre_d[i], cur_d[i]], [yd[i], yd[i]], color=LINE_GREY, lw=0.9, zorder=2)
    ax_d.scatter(pre_d, yd, s=20, facecolor="white", edgecolor=INK, linewidths=0.8, zorder=3, label="Pre-curation")
    ax_d.scatter(cur_d, yd, s=22, color=CT["teal"], edgecolors="white", linewidths=0.3, zorder=4, label="Curated baseline")

    for i, (_, v0, v1, txt) in enumerate(items_d):
        if i < 3:
            ax_d.text(max(v0, v1) + 4.2, yd[i], txt, va="center", ha="left", fontsize=spec.tick, color=TEXT_SOFT)
        else:
            ax_d.text(min(v0, v1) - 3.5, yd[i], txt, va="center", ha="right", fontsize=spec.tick, color=TEXT_SOFT)

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([it[0] for it in items_d])
    ax_d.invert_yaxis()
    ax_d.set_xlim(-3, 108)
    ax_d.set_xlabel("Genes (or scaled count)")
    clean_axes(ax_d, grid_axis="x")
    ax_d.legend(frameon=False, loc="center right")

    # Shared bottom legend combining Panel a (REML components) and Panel b (arm species)
    hs_a, ls_a = ax_a.get_legend_handles_labels()
    hs_b, ls_b = ax_b.get_legend_handles_labels()
    shared_legend(fig, handles=hs_a + hs_b, labels=ls_a + ls_b, ax=ax_leg, ncol=4)

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.04, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a, ax_b, ax_c, ax_d])
    export_1to1("Fig1", fig, spec)


if __name__ == "__main__":
    make_fig1()
