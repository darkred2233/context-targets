"""Figure 3 (180 x 124 mm, 1:1 double-column):
Independent eight-model dual-cytokine replication, 4-region semantic classifier
with marginals and partition thumbnail (`composition.md` Template 4), reference-free
split-half forest intervals, and 37-to-53-arm rank parity.
"""

from __future__ import annotations
import numpy as np
import pandas as pd

from nature_style import (
    new_figure,
    clean_axes,
    label_panels,
    reference_line,
)
from nature_panels import grouped_bars, forest, headroom
from nature_quadrant import (
    quadrants,
    region_background,
    divider,
    marginal_axes,
    marginal_dist,
    partition_legend,
    counts_table,
    sensitivity,
)
from theme_ct import (
    CT,
    INK,
    TEXT_SOFT,
    LINE_GREY,
    CYTOKINE_MARKS,
    build_cytokine_partition,
    T_CHER,
    T_HARD,
    export_1to1,
)


def make_fig3():
    fig, spec = new_figure("double", height_mm=124, preset="journal", constrained=True)
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.22, 0.92],
        width_ratios=[1.08, 1.0],
    )

    # Top-left: Semantic quadrant over all n = 200 (25 genes x 8 models) pairs + marginals
    ax_a = fig.add_subplot(gs[0, 0])
    # Top-right split into 8-model bars (top) + schematic partition_legend + summary (bottom)
    gs_tr = gs[0, 1].subgridspec(2, 2, height_ratios=[1.05, 0.95], width_ratios=[0.85, 1.35], hspace=0.28, wspace=0.06)
    ax_b = fig.add_subplot(gs_tr[0, :])
    ax_pleg = fig.add_subplot(gs_tr[1, 0])
    ax_pstat = fig.add_subplot(gs_tr[1, 1])

    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    enr = pd.read_csv(T_HARD / "enrichment.csv")
    rep = pd.read_csv(T_CHER / "cheruiyot_top25_replication.csv")
    rel = pd.read_csv(T_HARD / "reliability.csv")

    model_cols = ["b16", "ct26", "kpc", "llc", "mc38", "panc02", "renca", "yummer"]
    c_ifn = rep[(rep.method == "Core") & (rep.context == "Cytokine_IFNg")].set_index("gene")
    c_tnf = rep[(rep.method == "Core") & (rep.context == "Cytokine_TNFa")].set_index("gene").loc[c_ifn.index]

    x_pairs = c_ifn[model_cols].to_numpy(dtype=float).ravel()
    y_pairs = c_tnf[model_cols].to_numpy(dtype=float).ravel()

    # ------------------------------------------------------------------
    # Panel a (Hero): Semantic quadrant (`n = 200`) + marginal distributions
    # ------------------------------------------------------------------
    part = build_cytokine_partition(-2.0)
    print("--- Fig3 Quadrant Counts (n = 200 gene x model pairs) ---")
    print(counts_table(part, x_pairs, y_pairs))
    sens_rows = sensitivity(
        build_cytokine_partition,
        x_pairs,
        y_pairs,
        [-1.5, -2.0, -2.5],
        labels=["Z <= -1.5", "Z <= -2.0 (primary)", "Z <= -2.5"],
    )
    for slab, scnt in sens_rows:
        print("  sensitivity", slab, scnt)

    xlim_a, ylim_a = (-15.6, 3.2), (-15.6, 3.2)
    region_background(ax_a, part, xlim=xlim_a, ylim=ylim_a, alpha=0.26)
    divider(ax_a, x=-2.0, y=-2.0, color=INK, lw=0.75)

    # Single colour budget (`quadrant.md` §5): marks take their region's darker hue
    cls_names = [part.classify(xi, yi) for xi, yi in zip(x_pairs, y_pairs)]
    mark_cols = [CYTOKINE_MARKS[cn] for cn in cls_names]
    ax_a.scatter(
        x_pairs,
        y_pairs,
        s=11,
        c=mark_cols,
        alpha=0.72,
        edgecolors="white",
        linewidths=0.2,
        zorder=3,
    )

    # Overlay 6 ringed gene-median archetypes to anchor biological interpretation
    archetypes = [
        ("RNF31", (-11.2, -13.2)),
        ("ATG5", (-8.8, -5.8)),
        ("PTPN2", (-11.8, 1.4)),
        ("SOCS1", (-7.6, 1.6)),
        ("IKBKG", (1.0, -8.2)),
        ("RELA", (1.1, -5.0)),
    ]
    for g_key, (tx, ty) in archetypes:
        mx = float(c_ifn.loc[g_key, "median_z"])
        my = float(c_tnf.loc[g_key, "median_z"])
        mc = CYTOKINE_MARKS[part.classify(mx, my)]
        ax_a.scatter([mx], [my], s=32, facecolor=mc, edgecolor=INK, linewidths=0.8, zorder=5)
        ax_a.annotate(
            g_key,
            xy=(mx, my),
            xytext=(tx, ty),
            fontsize=spec.tick,
            ha="center",
            va="center",
            color=INK,
            arrowprops=dict(arrowstyle="-", lw=0.45, color=INK, shrinkA=1, shrinkB=2),
            zorder=6,
        )

    ax_a.set_xlabel(r"Cheruiyot IFN$\gamma$ robust $Z$ ($n = 200$ pairs)")
    ax_a.set_ylabel(r"Cheruiyot TNF$\alpha$ robust $Z$")
    clean_axes(ax_a, grid_axis=None, box=True)

    ax_top, ax_right = marginal_axes(ax_a, size="17%", pad=0.03)
    marginal_dist(ax_top, x_pairs, orient="x", bins=22, kde=True, color=CT["context"], fill="#b9d6e8")
    marginal_dist(ax_right, y_pairs, orient="y", bins=22, kde=True, color=CT["model"], fill="#f0c9b8")
    ax_top.axvline(-2.0, color=INK, ls="--", lw=0.65)
    ax_right.axhline(-2.0, color=INK, ls="--", lw=0.65)

    # ------------------------------------------------------------------
    # Panel b + Partition Thumbnail (`partition_legend` as schematic)
    # ------------------------------------------------------------------
    models = ["B16", "Renca", "KPC", "MC38", "YUMMER", "Panc02", "CT26", "LLC"]
    top_ifn = enr[(enr.pool == "Top25") & (enr.condition == "IFNg")].set_index("model").loc[models]
    top_tnf = enr[(enr.pool == "Top25") & (enr.condition == "TNFa")].set_index("model").loc[models]

    xb = np.arange(len(models))
    grouped_bars(
        ax_b,
        xb,
        {
            r"IFN$\gamma$ (46.5%)": 100 * top_ifn["rate"].to_numpy(),
            r"TNF$\alpha$ (47.5%)": 100 * top_tnf["rate"].to_numpy(),
        },
        colors=[CT["context"], CT["model"]],
        group_width=0.76,
    )
    reference_line(ax_b, "hline", value=3.53, color=INK, lw=0.65, label="Bg (3.4%)")
    headroom(ax_b, 100 * top_ifn["rate"].to_numpy(), frac=0.44)
    ax_b.set_xticklabels(models, rotation=26, ha="right")
    ax_b.set_ylabel("Hit rate (%)")
    clean_axes(ax_b, grid_axis="y")
    ax_b.legend(frameon=False, loc="upper right", ncol=2, columnspacing=0.8, handletextpad=0.35)

    # Schematic `0..1` partition thumbnail (`quadrant.md` §9)
    part_thumb = quadrants(
        0.5,
        0.5,
        names=(
            "40\n(20%)",
            "65\n(32%)",
            "53\n(27%)",
            "42\n(21%)",
        ),
        colors=part.colors,
    )
    partition_legend(
        part_thumb,
        xlim=(0, 1),
        ylim=(0, 1),
        ax=ax_pleg,
        dividers=dict(x=0.5, y=0.5, color=INK, lw=0.65),
        alpha=0.55,
        fontsize=spec.tick,
    )

    ax_pstat.axis("off")
    ax_pstat.text(
        0.00,
        0.50,
        "Partition (n = 200 pairs):\n"
        "• Dual-cytokine: 53 (26.5%)\n"
        "• IFNγ-selective: 40 (20.0%)\n"
        "• TNFα-selective: 42 (21.0%)\n"
        "• Sub-threshold: 65 (32.5%)\n"
        "• Jaccard: 53/135 (39.3%)",
        transform=ax_pstat.transAxes,
        va="center",
        ha="left",
        fontsize=spec.tick,
        color=TEXT_SOFT,
        linespacing=1.30,
    )

    # ------------------------------------------------------------------
    # Panel c: Reference-free split-half contrast Delta `forest()`
    # ------------------------------------------------------------------
    rows_c = [
        ("Top25", "delta", r"Top-25 direct $\Delta$"),
        ("Top25", "delta_double_centered", r"Top-25 centered $\Delta$"),
        ("Top100", "delta", r"Top-100 direct $\Delta$"),
        ("Top100", "delta_double_centered", r"Top-100 centered $\Delta$"),
        ("Autophagy25", "delta", r"Autophagy-10 direct $\Delta$"),
        ("Autophagy25", "delta_double_centered", r"Autophagy-10 centered $\Delta$"),
        ("Active", "delta", r"Active-2,684 direct $\Delta$"),
        ("Active", "delta_double_centered", r"Active-2,684 centered $\Delta$"),
    ]
    c_labs, c_est, c_lo, c_hi = [], [], [], []
    for pk, mk, lb in rows_c:
        r = rel[(rel.pool == pk) & (rel.metric == mk)].iloc[0]
        c_labs.append(lb)
        c_est.append(float(r["median"]))
        c_lo.append(float(r["split_low"]))
        c_hi.append(float(r["split_high"]))

    forest(
        ax_c,
        c_labs,
        c_est,
        c_lo,
        c_hi,
        reference=0.0,
        kind="point",
        color_excl=CT["context"],
        color_incl=LINE_GREY,
    )
    ax_c.set_xlim(-0.18, 0.66)
    ax_c.set_xlabel(r"Split-half Spearman $\rho$ (median, 95% interval)")
    clean_axes(ax_c, grid_axis="x")

    # ------------------------------------------------------------------
    # Panel d: 37-arm vs 53-arm Core Top-25 rank parity (`1:1 diagonal`)
    # ------------------------------------------------------------------
    r37 = c_ifn["rank_37"].to_numpy(dtype=float)
    r53 = c_ifn["rank_53"].to_numpy(dtype=float)
    in25 = r53 <= 25

    ax_d.set_xlim(0, 31)
    ax_d.set_ylim(0, 31)
    reference_line(ax_d, "diagonal", color=LINE_GREY, lw=0.7)
    reference_line(ax_d, "hline", value=25.5, color=CT["risk"], lw=0.65)
    ax_d.scatter(r37[in25], r53[in25], s=18, color=CT["teal"], edgecolors="white", linewidths=0.3, zorder=4, label="Retained in Top-25 (23/25)")
    ax_d.scatter(r37[~in25], r53[~in25], s=20, color=CT["risk"], marker="D", edgecolors="white", linewidths=0.3, zorder=5, label="Shifted to #26–27 (2/25)")

    for g_out, tx_o, ty_o in [("VPS4B", 18.8, 27.6), ("STUB1", 25.0, 28.6), ("ATG5", 9.2, 1.5), ("RNF31", 1.2, 8.8)]:
        gx, gy = float(c_ifn.loc[g_out, "rank_37"]), float(c_ifn.loc[g_out, "rank_53"])
        ax_d.annotate(
            g_out,
            xy=(gx, gy),
            xytext=(tx_o, ty_o),
            fontsize=spec.tick,
            color=TEXT_SOFT,
            arrowprops=dict(arrowstyle="-", lw=0.4, color=LINE_GREY, shrinkA=1, shrinkB=2),
        )

    ax_d.text(
        1.2,
        17.5,
        r"16,432-gene $\rho = 0.941$" "\nP0 measured: 26.2% → 25.9%\nMax-Z recall: 9/10 → 9/10",
        fontsize=spec.tick,
        color=TEXT_SOFT,
        linespacing=1.28,
    )
    ax_d.set_xlabel("Primary 37-arm Core rank")
    ax_d.set_ylabel("Expanded 53-arm Core rank")
    clean_axes(ax_d, grid_axis="both")
    ax_d.legend(frameon=False, loc="lower right")

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a, ax_b, ax_c, ax_d])
    export_1to1("Fig3", fig, spec)


if __name__ == "__main__":
    make_fig3()
