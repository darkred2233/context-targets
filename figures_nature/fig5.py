"""Figure 5 (180 x 128 mm, 1:1 double-column):
Decoupled discovery-versus-risk mirrored profile, split two-panel genome-wide
review-budget trajectories, gene-resolved 10-driver pathway recall profile, and
six-context visibility spans across 17 independent clinical references.

Design refinements aligned with reference comparisons (Li et al., Mol. Cancer
2022 Fig. 1C,E; Pacini et al., Nat. Commun. 2021 Fig. 3b) and `nature-figure-production`:
  * Panel `a`: Mirrored bars centered at 0 across fixed `METHOD_ORDER`, with
    explicit directional headers ("<- Admitted risks (/10)" vs "Recovered
    positives (/60) ->").
  * Panel `b` (Hero): Splits the six trajectories into two stacked shared-B
    sub-panels — top: recalled tumor risks (/10); bottom: flagged aligned
    independent clinical references (/17) — holding one fixed colour + marker
    per rule, aligning the vertical B = 681 quota line across both sub-panels,
    and explicitly noting Max-Z (9/10; 0/17) and its zero-line overlap with Global.
  * Panel `c`: Directly labels all 10 individual tumor-side risk genes across
    the 6 pathway clusters while distinguishing upstream QC anchors from non-QC risks.
  * Panel `d`: Partitions the 5 screen-active clinical sensitizers (protected by
    Max-Z, flagged by Context SD) from the 12 targets remaining at |Z| < 2.5
    across all six contexts.
"""

from __future__ import annotations
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

from nature_style import (
    new_figure,
    clean_axes,
    label_panels,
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
    T_CLEAN,
    export_1to1,
)


def make_fig5():
    fig, spec = new_figure("double", height_mm=128, preset="journal", constrained=True)
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.06, 1.12],
        width_ratios=[0.95, 1.15],
    )
    ax_a = fig.add_subplot(gs[0, 0])

    # Top-right split into dedicated 1-row method legend + two stacked shared-B panels
    gs_b = gs[0, 1].subgridspec(
        3, 1,
        height_ratios=[0.16, 1.00, 0.88],
        hspace=0.10,
    )
    ax_bleg = fig.add_subplot(gs_b[0, 0])
    ax_b_top = fig.add_subplot(gs_b[1, 0])
    ax_b_bot = fig.add_subplot(gs_b[2, 0], sharex=ax_b_top)

    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    disc = pd.read_csv(T_CLEAN / "discover_clean_parental.csv", index_col="gene")
    ind = pd.read_csv(T_CLEAN / "independent_risk_and_positive_audit.csv")
    ind_all = ind[ind.pool_policy == "all_16432"].set_index("method")
    clust = pd.read_csv(T_CLEAN / "risk_recall_by_pathway_cluster.csv")
    pos17 = pd.read_csv(T_CLEAN / "pos17_assay_visibility_audit.csv")

    contexts = [
        "CAR-T_Coculture",
        "CTL_Coculture",
        "Cytokine_IFNg",
        "Cytokine_TNFa",
        "NK_Coculture",
        "InVivo_WT_Immune",
    ]
    risk10 = sorted([g for gs_str in clust["genes"] for g in gs_str.split("|")])
    clin17 = pos17["gene"].tolist()

    # ------------------------------------------------------------------
    # Panel a: Mirrored diverging bars around x = 0 (fixed METHOD_ORDER)
    # ------------------------------------------------------------------
    pos_hits = ind_all.loc[METHOD_ORDER, "top100_pos_total"].to_numpy(dtype=float)
    risk_hits = np.array([int((disc.loc[risk10, m] <= 100).sum()) for m in METHOD_ORDER], dtype=float)

    ya = np.arange(len(METHOD_ORDER))
    ax_a.barh(ya, pos_hits, height=0.56, color=CT["context"], edgecolor="white", lw=0.3, zorder=3)
    ax_a.barh(ya, -risk_hits, height=0.56, color=CT["risk"], edgecolor="white", lw=0.3, zorder=3)
    reference_line(ax_a, "vline", value=0.0, color=INK, lw=0.8, ls="-")

    for i in range(len(ya)):
        ax_a.text(
            pos_hits[i] + 0.50, ya[i], f"{int(pos_hits[i])}",
            va="center", ha="left", fontsize=spec.tick, color=CT["context"],
        )
        ax_a.text(
            -risk_hits[i] - 0.50, ya[i], f"{int(risk_hits[i])}",
            va="center", ha="right", fontsize=spec.tick, color=CT["risk"],
        )

    # Direct directional headers above left and right halves (no box legend needed)
    ax_a.text(-0.55, -0.78, "← Risks (/10)", ha="right", va="bottom", fontsize=spec.tick, color=CT["risk"])
    ax_a.text(0.75, -0.78, "Recovered positives (/60) →", ha="left", va="bottom", fontsize=spec.tick, color=CT["context"])

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(METHOD_ORDER)
    ax_a.set_ylim(-1.18, len(ya) - 0.35)
    ax_a.invert_yaxis()
    ax_a.set_xlim(-12.2, 22.8)
    ax_a.set_xticks([-10, -5, 0, 5, 10, 15, 20])
    ax_a.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{int(abs(x))}"))
    ax_a.set_xlabel("Top-100 candidate count")
    clean_axes(ax_a, grid_axis="x")

    # ------------------------------------------------------------------
    # Panel b (Hero): Split shared-B trajectories — Top (/10 risks), Bottom (/17 clin.)
    # Fixed colour + marker per triage rule across both facets (Pacini Fig. 3b)
    # ------------------------------------------------------------------
    rank_maxz = disc["Worst_Context_Z"].rank(ascending=False, method="first")
    rank_gtol = disc["Global_Immune_Avg"].rank(ascending=False, method="first")
    rank_sd = disc[contexts].std(axis=1, ddof=0).rank(ascending=False, method="first")

    budgets = np.array([50, 100, 200, 350, 500, 681, 850, 1000, 1200])
    rules = [
        (rank_maxz, "Max-Z", CT["context"], "o", "-", 5),
        (rank_gtol, "Global (tol.)", CT["teal"], "^", "--", 4),
        (rank_sd, "Context SD", CT["risk"], "s", "-", 3),
    ]

    leg_handles, leg_labels = [], []
    for r_ser, r_name, r_col, r_mk, r_ls, r_zo in rules:
        rec = np.array([int((r_ser.loc[risk10] <= b).sum()) for b in budgets], dtype=float)
        cln = np.array([int((r_ser.loc[clin17] <= b).sum()) for b in budgets], dtype=float)

        (ln_top,) = ax_b_top.plot(
            budgets, rec,
            color=r_col, lw=1.15 if r_name == "Max-Z" else 0.95,
            ls=r_ls, marker=r_mk, ms=3.0,
            markerfacecolor="white" if r_name == "Global (tol.)" else r_col,
            markeredgewidth=0.8, zorder=r_zo, label=r_name,
        )
        ax_b_bot.plot(
            budgets, cln,
            color=r_col, lw=1.15 if r_name == "Max-Z" else 0.95,
            ls=r_ls, marker=r_mk,
            ms=4.0 if r_name == "Global (tol.)" else 2.8,
            markerfacecolor="none" if r_name == "Global (tol.)" else r_col,
            markeredgewidth=0.85,
            zorder=6 if r_name == "Global (tol.)" else r_zo,
        )
        leg_handles.append(ln_top)
        leg_labels.append(r_name)

    ax_bleg.axis("off")
    ax_bleg.legend(
        handles=leg_handles,
        labels=leg_labels,
        loc="center",
        ncol=3,
        frameon=False,
        columnspacing=1.1,
        handlelength=1.6,
        handletextpad=0.4,
    )

    # Aligned vertical dashed line at B = 681 across BOTH stacked sub-panels
    reference_line(ax_b_top, "vline", value=681, color=INK, lw=0.8, ls="--")
    reference_line(ax_b_bot, "vline", value=681, color=INK, lw=0.8, ls="--")

    # Emphasize Max-Z operating points at B = 681
    ax_b_top.scatter([681], [9], s=32, facecolor=CT["context"], edgecolor=INK, linewidths=0.8, zorder=7)
    ax_b_bot.scatter([681], [0], s=32, facecolor=CT["context"], edgecolor=INK, linewidths=0.8, zorder=7)

    ax_b_top.annotate(
        "B = 681: Max-Z 9/10\n(SD 10/10 | Global 4/10)",
        xy=(681, 9.0),
        xytext=(725, 6.4),
        fontsize=spec.tick,
        color=INK,
        va="center",
        linespacing=1.20,
        arrowprops=dict(arrowstyle="-", lw=0.5, color=INK, shrinkA=1, shrinkB=3),
    )
    ax_b_bot.annotate(
        "Max-Z: 0/17\n(overlaps Global 0/17)",
        xy=(681, 0.0),
        xytext=(725, 2.15),
        fontsize=spec.tick,
        color=INK,
        va="center",
        linespacing=1.20,
        arrowprops=dict(arrowstyle="-", lw=0.5, color=INK, shrinkA=1, shrinkB=3),
    )
    ax_b_bot.text(662, 5.45, "SD: 5/17", ha="right", va="bottom", fontsize=spec.tick, color=CT["risk"])

    ax_b_top.set_ylim(-0.6, 11.2)
    ax_b_top.set_yticks([0, 2, 4, 6, 8, 10])
    ax_b_top.set_ylabel("Risks (/10)")
    ax_b_top.tick_params(labelbottom=False)
    clean_axes(ax_b_top, grid_axis="y")

    ax_b_bot.set_xlim(25, 1235)
    ax_b_bot.set_xticks([50, 250, 450, 681, 950, 1200])
    ax_b_bot.set_ylim(-0.75, 7.2)
    ax_b_bot.set_yticks([0, 2, 4, 6])
    ax_b_bot.set_ylabel("Clinical (/17)")
    ax_b_bot.set_xlabel("Genome-wide review budget B (flagged genes)")
    clean_axes(ax_b_bot, grid_axis="y")

    # ------------------------------------------------------------------
    # Panel c: All 10 individual tumor-risk drivers across 6 pathway clusters
    # ------------------------------------------------------------------
    qc_anchors = {"B2M", "IFNGR1", "JAK1"}
    c_labels = [
        "MHC-I presentation",
        r"IFN$\gamma$R–JAK signaling",
        "CD58–CD2 adhesion",
        "PTEN–PI3K exclusion",
        "KEAP1–NRF2 axis",
        "STK11–LKB1 cold TME",
    ]
    yc = np.arange(len(c_labels))
    reference_line(ax_c, "vline", value=2.5, color=CT["risk"], lw=0.8)

    # Custom non-overlapping gene-label placements (dy_pt, dx_z, dy_txt, ha_txt)
    gene_label_Pos = {
        "TAP2":   (-0.18, -0.30, -0.10, "right"),
        "TAPBP":  ( 0.20,  0.30,  0.12, "left"),
        "B2M":    (-0.10,  0.00, -0.26, "center"),
        "IFNGR1": ( 0.00,  0.00, -0.27, "center"),
        "JAK2":   ( 0.20, -0.32,  0.08, "right"),
        "JAK1":   (-0.16,  0.00, -0.26, "center"),
        "CD58":   ( 0.00,  0.42,  0.00, "left"),
        "PTEN":   ( 0.00,  0.42,  0.00, "left"),
        "KEAP1":  ( 0.00,  0.42,  0.00, "left"),
        "STK11":  ( 0.00,  0.95,  0.00, "left"),
    }

    for i, r_cl in clust.iterrows():
        g_list = sorted(r_cl["genes"].split("|"), key=lambda g: float(disc.loc[g, "Worst_Context_Z"]))
        z_vals = [float(disc.loc[g, "Worst_Context_Z"]) for g in g_list]
        ax_c.plot([0.0, max(z_vals)], [i, i], color=FAINT_GREY, lw=0.75, zorder=1)

        for g_sym, zv in zip(g_list, z_vals):
            dy_c, dx_t, dy_t, ha_t = gene_label_Pos[g_sym]
            is_qc = g_sym in qc_anchors
            m_col = CT["context"] if zv >= 2.5 else CT["model"]
            if is_qc:
                ax_c.scatter([zv], [i + dy_c], s=22, marker="^", facecolor="white", edgecolor=m_col, linewidths=0.95, zorder=4)
            else:
                ax_c.scatter([zv], [i + dy_c], s=20, marker="o", color=m_col, edgecolors="white", linewidths=0.3, zorder=4)

            if len(g_list) > 1:
                ax_c.text(
                    zv + dx_t, i + dy_c + dy_t, g_sym,
                    ha=ha_t, va="center", fontsize=spec.tick, color=TEXT_SOFT,
                )
            else:
                tag = (
                    f"{g_sym} ({r_cl['recalled_count']})"
                    if zv >= 2.5
                    else f"{g_sym} (+1.89; 0/1 → TSG caught)"
                )
                ax_c.text(
                    max(zv, 2.5) + 0.35, i, tag,
                    ha="left", va="center", fontsize=spec.tick,
                    color=TEXT_SOFT if zv >= 2.5 else CT["model"],
                )

        if len(g_list) > 1:
            ax_c.text(
                max(z_vals) + 0.55, i, f"{r_cl['recalled_count']}",
                va="center", ha="left", fontsize=spec.tick, color=CT["context"],
            )

    p_nonqc = ax_c.scatter([], [], s=18, marker="o", color=CT["context"], label="Non-QC risk (6/7)")
    p_qc = ax_c.scatter([], [], s=18, marker="^", facecolor="white", edgecolor=CT["context"], linewidths=0.95, label="QC anchor (3/3)")
    ax_c.legend(handles=[p_nonqc, p_qc], frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.30))

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(c_labels)
    ax_c.set_ylim(-0.65, len(yc) - 0.35)
    ax_c.invert_yaxis()
    ax_c.set_xlim(-0.4, 18.8)
    ax_c.set_xlabel("Worst-context resistance Z (Max-Z)")
    clean_axes(ax_c, grid_axis="x")

    # ------------------------------------------------------------------
    # Panel d: Six-context Z spans across 17 aligned independent clinical targets
    # ------------------------------------------------------------------
    p17 = pos17.sort_values("Best_Context_Z", ascending=True).reset_index(drop=True)
    yd = np.arange(len(p17))
    state_bands(ax_d, [(-2.5, 2.5)], color=FAINT_GREY, alpha=0.18, orient="x")
    reference_line(ax_d, "vline", value=-2.5, color=CT["context"], lw=0.65)
    reference_line(ax_d, "vline", value=2.5, color=CT["risk"], lw=0.75)
    reference_line(ax_d, "hline", value=4.5, color=LINE_GREY, lw=0.55, ls=":")

    for i, r in p17.iterrows():
        act_t = r["Best_Context_Z"] <= -2.5
        lc = CT["context"] if act_t else LINE_GREY
        ax_d.plot([r["Best_Context_Z"], r["Worst_Context_Z"]], [i, i], color=lc, lw=0.85, zorder=2)
        ax_d.scatter([r["Best_Context_Z"]], [i], color=lc, s=12, edgecolors="white", linewidths=0.2, zorder=3)
        ax_d.scatter([r["Worst_Context_Z"]], [i], color=INK, s=12, marker="D", edgecolors="white", linewidths=0.2, zorder=4)

    ax_d.text(
        -12.8, 3.55,
        "Active: 5/17 (SD-flagged;\n0/5 flagged by Max-Z)",
        fontsize=spec.tick, color=CT["context"], va="center", linespacing=1.18,
    )
    ax_d.text(
        -12.8, 12.6,
        "All 6 contexts sub-threshold:\n"
        "• |Z| < 2.5: 12/17\n"
        "• |Z| < 2.0: 9/17\n"
        "• |Z| < 1.5: 3/17",
        fontsize=spec.tick, color=TEXT_SOFT, va="center", linespacing=1.24,
    )

    p_min = ax_d.scatter([], [], s=14, marker="o", color=CT["context"], label="Min-Z (best context)")
    p_max = ax_d.scatter([], [], s=14, marker="D", color=INK, label="Max-Z (worst context)")
    ax_d.legend(
        handles=[p_min, p_max],
        frameon=False,
        loc="center left",
        bbox_to_anchor=(0.01, 0.44),
        handletextpad=0.35,
    )

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(p17["gene"])
    ax_d.invert_yaxis()
    ax_d.set_xlim(-13.3, 3.6)
    ax_d.set_xlabel("Six-context robust Z span (Min-Z to Max-Z)")
    clean_axes(ax_d, grid_axis="x")

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a, ax_bleg, ax_c, ax_d])
    export_1to1("Fig5", fig, spec)


if __name__ == "__main__":
    make_fig5()
