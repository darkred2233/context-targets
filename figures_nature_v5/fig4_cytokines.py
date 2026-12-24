"""Figure 4 (180 x 128 mm, 1:1 double-column — Manuscript §2.3):
Independent eight-model dual-cytokine replication resolves >13-fold front-loaded
enrichment, pathway-specific sensitivity regimes, reference-free split-half stability,
and 37-to-53-arm benchmark rank invariance.

Panels:
  a (Hero): 4-region dual-cytokine classifier (Z <= -2.0) over all n = 200 pairs
    with aligned top/right marginal distributions and 8 ringed functional-module
    gene medians (RNF31, ATG5, RBCK1, TRAF2, PTPN2, SOCS1, IKBKG, RELA), paired with
    a self-contained 2x2 schematic partition thumbnail (zero bullet-list prose).
  b: Per-model and overall (n = 200) Top-25 sensitization hit rates vs matched
    model library backgrounds (46.5% vs 3.53% [13.2x]; 47.5% vs 3.32% [14.3x]).
  c: Paired split-half Spearman reliability forest plot for reference-free direct
    sgRNA contrast Delta vs double-centered Delta across 1,000 balanced 2+2 splits.
  d: Complete Top-34 transition parity between 37-arm and 53-arm Core rankings
    (showing retained 23/25, shifted VPS4B/STUB1, AND incoming IKBKB/SHARPIN) plus
    a 16,432-gene full-genome density inset (Spearman rho = 0.941).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from theme_v5 import (
    CACHE_DIR,
    CYTOKINE_MARKS,
    FAINT_GREY,
    INK,
    LINE_GREY,
    PAL,
    TEXT_SOFT,
    T_CHER,
    T_HARD,
    VAL_TINT,
    build_cytokine_partition,
    clean_axes,
    export_v5,
    gene_module_info,
    label_panels,
    lighten,
    new_figure,
    reference_line,
)
from nature_quadrant import divider, marginal_axes, marginal_dist, partition_legend, quadrants, region_background


def make_fig4():
    fig, spec = new_figure("double", height_mm=128, preset="journal", constrained=True)
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.22, 0.96],
        width_ratios=[1.08, 1.0],
    )

    ax_a = fig.add_subplot(gs[0, 0])

    # Top-right split cleanly: Top = 8-model + Overall enrichment chart (`b`);
    # Bottom = Graphic 2x2 partition schematic + Jaccard bar (no prose bullet dump!)
    gs_tr = gs[0, 1].subgridspec(2, 2, height_ratios=[1.22, 0.78], width_ratios=[1.12, 1.0])
    ax_b = fig.add_subplot(gs_tr[0, :])
    ax_pleg = fig.add_subplot(gs_tr[1, 0])
    ax_jacc = fig.add_subplot(gs_tr[1, 1])

    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    enr = pd.read_csv(T_HARD / "enrichment.csv")
    rep = pd.read_csv(T_CHER / "cheruiyot_top25_replication.csv")
    rel = pd.read_csv(T_HARD / "reliability.csv")
    ovl = pd.read_csv(T_HARD / "paired_overlap.csv").set_index("threshold")
    r53_all = pd.read_csv(CACHE_DIR / "ranks_37_vs_53_all16432.csv")

    model_cols = ["b16", "ct26", "kpc", "llc", "mc38", "panc02", "renca", "yummer"]
    c_ifn = rep[(rep.method == "Core") & (rep.context == "Cytokine_IFNg")].set_index("gene")
    c_tnf = rep[(rep.method == "Core") & (rep.context == "Cytokine_TNFa")].set_index("gene").loc[c_ifn.index]

    x_pairs = c_ifn[model_cols].to_numpy(dtype=float).ravel()
    y_pairs = c_tnf[model_cols].to_numpy(dtype=float).ravel()

    # ==================================================================
    # PANEL A: 4-Region Dual-Cytokine Classifier + Marginals + 8 Archetypes
    # ==================================================================
    part = build_cytokine_partition(-2.0)
    xlim_a, ylim_a = (-15.6, 3.2), (-15.6, 3.2)
    region_background(ax_a, part, xlim=xlim_a, ylim=ylim_a, alpha=0.28)
    divider(ax_a, x=-2.0, y=-2.0, color=INK, lw=0.8)

    cls_names = [part.classify(xi, yi) for xi, yi in zip(x_pairs, y_pairs)]
    mark_cols = [CYTOKINE_MARKS[cn] for cn in cls_names]
    ax_a.scatter(
        x_pairs, y_pairs,
        s=11, c=mark_cols, alpha=0.70, edgecolors="white", linewidths=0.22, zorder=3,
    )

    # All 8 archetypes named in Manuscript §2.3, shape-coded by pathway module
    archetypes = [
        ("RNF31", (-9.4, -13.6)),
        ("RBCK1", (-11.8, -9.8)),
        ("TRAF2", (-11.8, -6.2)),
        ("ATG5",  (-9.0, -3.3)),
        ("PTPN2", (-12.2, 1.4)),
        ("SOCS1", (-7.4, 1.7)),
        ("IKBKG", (1.2, -9.5)),
        ("RELA",  (1.3, -4.6)),
    ]
    for g_key, (tx, ty) in archetypes:
        mx = float(c_ifn.loc[g_key, "median_z"])
        my = float(c_tnf.loc[g_key, "median_z"])
        _, _, m_shape = gene_module_info(g_key)
        mc = CYTOKINE_MARKS[part.classify(mx, my)]
        ax_a.scatter([mx], [my], s=32, marker=m_shape, facecolor=mc, edgecolor=INK, linewidths=0.85, zorder=5)
        ax_a.annotate(
            g_key,
            xy=(mx, my),
            xytext=(tx, ty),
            fontsize=5.9,
            fontweight="bold",
            ha="center",
            va="center",
            color=INK,
            arrowprops=dict(arrowstyle="-", lw=0.45, color=INK, shrinkA=1, shrinkB=2.5),
            zorder=6,
        )

    ax_a.set_xlabel(r"Cheruiyot IFN$\gamma$ robust $Z$ ($n = 200$ pairs)")
    ax_a.set_ylabel(r"Cheruiyot TNF$\alpha$ robust $Z$")
    clean_axes(ax_a, grid_axis=None, box=True)

    ax_top, ax_right = marginal_axes(ax_a, size="16%", pad=0.03)
    marginal_dist(ax_top, x_pairs, orient="x", bins=22, kde=True, color=PAL["core"], fill="#B8D7EA")
    marginal_dist(ax_right, y_pairs, orient="y", bins=22, kde=True, color=PAL["model"], fill="#F2C8B6")
    ax_top.axvline(-2.0, color=INK, ls="--", lw=0.65)
    ax_right.axhline(-2.0, color=INK, ls="--", lw=0.65)

    # ==================================================================
    # PANEL B: 8-Model + Overall Enrichment vs Matched Library Background
    # ==================================================================
    models = ["B16", "Renca", "KPC", "MC38", "YUMMER", "Panc02", "CT26", "LLC"]
    top_ifn = enr[(enr.pool == "Top25") & (enr.condition == "IFNg")].set_index("model")
    top_tnf = enr[(enr.pool == "Top25") & (enr.condition == "TNFa")].set_index("model")

    x_labels_b = models + ["All 8"]
    xb = np.arange(len(x_labels_b), dtype=float)
    xb[-1] += 0.35  # visually separate overall summary bar

    r_ifn = np.r_[100.0 * top_ifn.loc[models, "rate"].to_numpy(), 100.0 * float(top_ifn.loc["pooled", "rate"])]
    r_tnf = np.r_[100.0 * top_tnf.loc[models, "rate"].to_numpy(), 100.0 * float(top_tnf.loc["pooled", "rate"])]
    bg_ifn = np.r_[100.0 * top_ifn.loc[models, "background"].to_numpy(), 100.0 * float(top_ifn.loc["pooled", "background"])]
    bg_tnf = np.r_[100.0 * top_tnf.loc[models, "background"].to_numpy(), 100.0 * float(top_tnf.loc["pooled", "background"])]

    ax_b.axvspan(xb[-1] - 0.52, xb[-1] + 0.52, color=VAL_TINT, alpha=0.85, zorder=0, lw=0)
    w_bar = 0.34
    ax_b.bar(xb - w_bar / 2, r_ifn, width=w_bar, color=PAL["core"], edgecolor="white", lw=0.25, zorder=3, label=r"IFN$\gamma$ (46.5%)")
    ax_b.bar(xb + w_bar / 2, r_tnf, width=w_bar, color=PAL["model"], edgecolor="white", lw=0.25, zorder=3, label=r"TNF$\alpha$ (47.5%)")

    # Per-model matched genome background markers
    ax_b.scatter(xb - w_bar / 2, bg_ifn, s=9, facecolor="white", edgecolor=INK, linewidths=0.65, zorder=5, label="Library bg (3.3–3.5%)")
    ax_b.scatter(xb + w_bar / 2, bg_tnf, s=9, facecolor="white", edgecolor=INK, linewidths=0.65, zorder=5)

    # Fold-enrichment callout above Overall column
    ax_b.text(xb[-1], max(r_ifn[-1], r_tnf[-1]) + 4.0, "13.2× / 14.3×", ha="center", va="bottom",
              fontsize=5.8, fontweight="bold", color=INK)

    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(x_labels_b, rotation=26, ha="right")
    ax_b.set_xlim(-0.65, xb[-1] + 0.62)
    ax_b.set_ylim(0, 96)
    ax_b.set_yticks([0, 30, 60, 90])
    ax_b.set_ylabel("Top-25 hit rate (%)")
    clean_axes(ax_b, grid_axis="y")
    ax_b.legend(frameon=False, loc="upper left", ncol=3, columnspacing=0.65, handletextpad=0.3, fontsize=5.8)

    # Self-contained 2x2 schematic partition thumbnail (`quadrant.md` §9)
    cnts = part.counts(x_pairs, y_pairs)
    part_thumb = quadrants(
        0.5, 0.5,
        names=(
            f"IFNγ only\n{cnts['IFNγ-selective']} (20%)",
            f"Sub-thresh.\n{cnts['Sub-threshold']} (32.5%)",
            f"Dual hit\n{cnts['Dual-cytokine']} (26.5%)",
            f"TNFα only\n{cnts['TNFα-selective']} (21%)",
        ),
        colors=part.colors,
    )
    partition_legend(
        part_thumb, xlim=(0, 1), ylim=(0, 1), ax=ax_pleg,
        dividers=dict(x=0.5, y=0.5, color=INK, lw=0.65),
        alpha=0.58, fontsize=5.3,
    )
    ax_pleg.set_aspect("auto")

    # Visual Jaccard overlap across threshold sensitivity (|Z| >= 1.5, 2.0, 2.5) instead of text bullets!
    ths = [1.5, 2.0, 2.5]
    yj = np.arange(len(ths))
    jaccs = [100.0 * float(ovl.loc[t, "jaccard"]) for t in ths]
    j_lo = [100.0 * float(ovl.loc[t, "loo_min"]) for t in ths]
    j_hi = [100.0 * float(ovl.loc[t, "loo_max"]) for t in ths]
    j_cols = [FAINT_GREY, PAL["dual"], FAINT_GREY]
    ax_jacc.barh(yj, jaccs, height=0.48, color=j_cols, edgecolor="white", lw=0.3, zorder=2)
    for i in range(len(ths)):
        ax_jacc.plot([j_lo[i], j_hi[i]], [yj[i], yj[i]], color=INK, lw=0.85, zorder=4)
        fw = "bold" if ths[i] == 2.0 else "normal"
        ax_jacc.text(j_hi[i] + 1.8, yj[i], f"{jaccs[i]:.1f}%", va="center", ha="left", fontsize=5.6, fontweight=fw, color=INK)
    ax_jacc.set_yticks(yj)
    ax_jacc.set_yticklabels([r"$Z\leq-1.5$", r"$Z\leq-2.0$", r"$Z\leq-2.5$"])
    ax_jacc.invert_yaxis()
    ax_jacc.set_xlim(0, 68)
    ax_jacc.set_xticks([0, 30, 60])
    ax_jacc.set_xlabel("Dual Jaccard (%)")
    clean_axes(ax_jacc, grid_axis="x")

    # ==================================================================
    # PANEL C: Paired Split-Half Contrast Reliability (Direct vs Double-Centered)
    # ==================================================================
    pools_c = [
        ("Top25", "Core Top-25\n(n = 25)"),
        ("Top100", "Core Top-100\n(n = 96)"),
        ("Autophagy25", "Top-25 Autophagy\n(n = 10)"),
        ("Active", "Active background\n(n = 2,684)"),
    ]
    yc = np.arange(len(pools_c), dtype=float)
    reference_line(ax_c, "vline", value=0.0, color=INK, lw=0.75, ls="-")

    for i, (pk, _) in enumerate(pools_c):
        for dy_m, mk, mcol, mfc, mlbl in [
            (-0.14, "delta", PAL["core"], PAL["core"], r"Direct reference-free $\Delta$"),
            (+0.14, "delta_double_centered", PAL["global"], "white", r"Double-centered $\Delta$ (G×M)"),
        ]:
            r = rel[(rel.pool == pk) & (rel.metric == mk)].iloc[0]
            med_v, lo_v, hi_v = float(r["median"]), float(r["split_low"]), float(r["split_high"])
            excl_zero = (lo_v > 0.0) or (hi_v < 0.0)
            c_use = mcol if excl_zero else LINE_GREY
            fc_use = c_use if mfc != "white" else "white"
            ax_c.plot([lo_v, hi_v], [yc[i] + dy_m, yc[i] + dy_m], color=c_use, lw=1.0, zorder=3)
            ax_c.scatter([med_v], [yc[i] + dy_m], s=20, facecolor=fc_use, edgecolor=c_use, linewidths=0.95,
                         zorder=4, label=mlbl if i == 0 else "_nolegend_")
            if i == 0:
                ax_c.text(hi_v + 0.015, yc[i] + dy_m, f"{med_v:.3f}", va="center", ha="left", fontsize=5.7, color=c_use, fontweight="bold")

    ax_c.text(0.98, 0.78, "Top-25 RMS contrast:\nq = 0.0104\nAutophagy G×M: 2.2%",
              transform=ax_c.transAxes, ha="right", va="center", fontsize=5.6, color=TEXT_SOFT, linespacing=1.22)

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([p[1] for p in pools_c])
    ax_c.invert_yaxis()
    ax_c.set_ylim(3.55, -0.55)
    ax_c.set_xlim(-0.16, 0.73)
    ax_c.set_xlabel(r"2+2 sgRNA split-half Spearman $\rho$ (median, 95% interval)")
    ax_c.legend(frameon=False, loc="lower right", handletextpad=0.35, fontsize=5.8)
    clean_axes(ax_c, grid_axis="x")

    # ==================================================================
    # PANEL D: Complete Top-34 37a-vs-53a Transition Window + Full-Genome Inset
    # ==================================================================
    sub34 = r53_all[(r53_all.Core_37 <= 34) | (r53_all.Core_53 <= 34)].copy()
    keep_mask = (sub34.Core_37 <= 25) & (sub34.Core_53 <= 25)
    exit_mask = (sub34.Core_37 <= 25) & (sub34.Core_53 > 25)
    enter_mask = (sub34.Core_37 > 25) & (sub34.Core_53 <= 25)
    other_mask = ~(keep_mask | exit_mask | enter_mask)

    ax_d.set_xlim(0, 35.5)
    ax_d.set_ylim(0, 35.5)
    ax_d.add_patch(
        plt_rect := __import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
            (0, 0), 25.5, 25.5, facecolor=VAL_TINT, alpha=0.55, edgecolor="none", zorder=0
        )
    )
    reference_line(ax_d, "diagonal", color=LINE_GREY, lw=0.7)
    reference_line(ax_d, "hline", value=25.5, color=PAL["risk"], lw=0.65, ls="--")
    reference_line(ax_d, "vline", value=25.5, color=PAL["model"], lw=0.65, ls="--")

    ax_d.scatter(sub34.loc[other_mask, "Core_37"], sub34.loc[other_mask, "Core_53"],
                 s=11, color=FAINT_GREY, alpha=0.6, edgecolors="none", zorder=2)
    ax_d.scatter(sub34.loc[keep_mask, "Core_37"], sub34.loc[keep_mask, "Core_53"],
                 s=18, color=PAL["global"], edgecolors="white", linewidths=0.3, zorder=4, label="Retained (23/25)")
    ax_d.scatter(sub34.loc[exit_mask, "Core_37"], sub34.loc[exit_mask, "Core_53"],
                 s=22, color=PAL["risk"], marker="D", edgecolors="white", linewidths=0.3, zorder=5, label="Shifted #26–27 (2)")
    ax_d.scatter(sub34.loc[enter_mask, "Core_37"], sub34.loc[enter_mask, "Core_53"],
                 s=26, color=PAL["model"], marker="^", edgecolors="white", linewidths=0.3, zorder=5, label="Entered Top-25 (2)")

    # Label all 4 boundary transitions + RNF31 & ATG5
    r53_idx = r53_all.set_index("gene")
    callouts_d = [
        ("VPS4B",   (15.5, 28.5), PAL["risk"]),
        ("STUB1",   (22.2, 31.8), PAL["risk"]),
        ("IKBKB",   (29.8, 17.0), PAL["model"]),
        ("SHARPIN", (30.5, 23.8), PAL["model"]),
        ("RNF31",   (4.8, 1.3),   INK),
        ("ATG5",    (10.5, 2.2),  INK),
    ]
    for g_sym, (tx_d, ty_d), col_d in callouts_d:
        gx = float(r53_idx.loc[g_sym, "Core_37"])
        gy = float(r53_idx.loc[g_sym, "Core_53"])
        ax_d.annotate(
            g_sym,
            xy=(gx, gy),
            xytext=(tx_d, ty_d),
            fontsize=5.6,
            fontweight="bold" if g_sym in {"VPS4B", "STUB1", "IKBKB", "SHARPIN"} else "normal",
            color=col_d,
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=col_d, shrinkA=1, shrinkB=2),
            zorder=6,
        )

    # Full-genome 16,432-gene rank parity inset in top-left open space (`Core_37 <= 14, Core_53 >= 19`)
    ax_in = ax_d.inset_axes([0.04, 0.56, 0.36, 0.38])
    ax_in.hexbin(r53_all["core_z_37"], r53_all["core_z_53"], gridsize=28, cmap="Blues", bins="log", mincnt=1, linewidths=0)
    ax_in.plot([-3, 8], [-3, 8], color=INK, ls="--", lw=0.5)
    ax_in.set_xlim(-3.2, 8.2)
    ax_in.set_ylim(-3.2, 8.2)
    ax_in.set_xticks([])
    ax_in.set_yticks([])
    ax_in.text(0.06, 0.92, r"All 16,432" "\n" r"$\rho = 0.941$", transform=ax_in.transAxes,
               ha="left", va="top", fontsize=5.3, color=INK, fontweight="bold")
    for sp in ax_in.spines.values():
        sp.set_linewidth(0.5)
        sp.set_edgecolor(LINE_GREY)

    ax_d.set_xlabel("Primary 37-arm Core rank")
    ax_d.set_ylabel("Expanded 53-arm Core rank")
    clean_axes(ax_d, grid_axis="both")
    ax_d.legend(frameon=False, loc="lower right", fontsize=5.5, handletextpad=0.25, borderaxespad=0.1)

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a, ax_b, ax_c, ax_d])
    export_v5("Fig4", fig, spec)


if __name__ == "__main__":
    make_fig4()
