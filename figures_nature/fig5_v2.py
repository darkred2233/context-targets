"""Figure 5 v2 (180 x 134 mm, 1:1 double-column):
Fixed-budget multi-dimensional triage trade-offs: mirrored Top-100 counts,
exact integer right-continuous review-budget step curves (B = 50..1,200) with
embedded B = 681 summary table, threshold-resolved 10-gene pathway recall,
and 17-gene clinical-reference six-context Z spans.

Saved separately as `Fig5_v2.{pdf,svg,png}` alongside existing `Fig5.*`.
All counts, step jumps, and threshold positions are computed directly from
the source CSV tables (`workflow.md` §7, `style.md` §6, §9).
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

# Desaturated non-red comparators for Panel 5b (>= 13 L* apart + dual-encoded)
# so Panel 5a's brick-red stays exclusively bound to "tumor-side risk" (`style.md` §9-10)
COL_GLOBAL_TOL = "#6BA396"   # muted sage-teal (L* ~63, dashed)
COL_CONTEXT_SD = "#504658"   # muted slate-plum (L* ~31, dash-dot)


def make_fig5_v2():
    fig, spec = new_figure("double", height_mm=136, preset="journal", constrained=True)
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.15, 1.08],
        width_ratios=[0.93, 1.17],
    )
    ax_a = fig.add_subplot(gs[0, 0])

    # Hero Panel b: compact 3-row legend/result table + two stacked shared-B step plots
    gs_b = gs[0, 1].subgridspec(
        3, 1,
        height_ratios=[0.48, 1.00, 0.92],
        hspace=0.10,
    )
    ax_btbl = fig.add_subplot(gs_b[0, 0])
    ax_b_top = fig.add_subplot(gs_b[1, 0])
    ax_b_bot = fig.add_subplot(gs_b[2, 0], sharex=ax_b_top)

    # Bottom row: matching outside-legend header strips above Panels c and d
    gs_c = gs[1, 0].subgridspec(2, 1, height_ratios=[0.14, 1.0], hspace=0.08)
    ax_cleg = fig.add_subplot(gs_c[0, 0])
    ax_c = fig.add_subplot(gs_c[1, 0])

    gs_d = gs[1, 1].subgridspec(2, 1, height_ratios=[0.14, 1.0], hspace=0.08)
    ax_dleg = fig.add_subplot(gs_d[0, 0])
    ax_d = fig.add_subplot(gs_d[1, 0])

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
    n_risk_tot = len(risk10)
    n_clin_tot = len(clin17)
    n_pos_tot = int(ind_all["n_positive"].iloc[0])

    # ------------------------------------------------------------------
    # Panel a: Lighter-weight mirrored bars around x = 0 (fixed METHOD_ORDER)
    # ------------------------------------------------------------------
    pos_hits = ind_all.loc[METHOD_ORDER, "top100_pos_total"].to_numpy(dtype=float)
    risk_hits = np.array([int((disc.loc[risk10, m] <= 100).sum()) for m in METHOD_ORDER], dtype=float)

    ya = np.arange(len(METHOD_ORDER))
    ax_a.barh(ya, pos_hits, height=0.42, color=CT["context"], alpha=0.88, edgecolor="white", lw=0.3, zorder=3)
    ax_a.barh(ya, -risk_hits, height=0.42, color=CT["risk"], alpha=0.88, edgecolor="white", lw=0.3, zorder=3)
    reference_line(ax_a, "vline", value=0.0, color=INK, lw=0.75, ls="-")

    for i in range(len(ya)):
        ax_a.text(
            pos_hits[i] + 0.50, ya[i], f"{int(pos_hits[i])}",
            va="center", ha="left", fontsize=spec.tick, color=CT["context"],
        )
        ax_a.text(
            -risk_hits[i] - 0.50, ya[i], f"{int(risk_hits[i])}",
            va="center", ha="right", fontsize=spec.tick, color=CT["risk"],
        )

    ax_a.text(
        -0.45, -0.82,
        f"Risks in top 100 (of {n_risk_tot})",
        ha="right", va="bottom", fontsize=spec.tick, color=CT["risk"],
    )
    ax_a.text(
        0.55, -0.82,
        f"Positives in top 100 (of {n_pos_tot})",
        ha="left", va="bottom", fontsize=spec.tick, color=CT["context"],
    )

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(METHOD_ORDER)
    ax_a.set_ylim(-1.22, len(ya) - 0.38)
    ax_a.invert_yaxis()
    ax_a.set_xlim(-15.8, 22.8)
    ax_a.set_xticks([-10, -5, 0, 5, 10, 15, 20])
    ax_a.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{int(abs(x))}"))
    ax_a.set_xlabel("Genes in top 100 (count)")
    clean_axes(ax_a, grid_axis="x")

    # ------------------------------------------------------------------
    # Panel b (Hero): Exact integer right-continuous step curves (B = 50..1,200)
    # paired with merged 3-row legend + B = 681 count table
    # ------------------------------------------------------------------
    z_thresh = 2.5
    b_ref = int((disc["Worst_Context_Z"] >= z_thresh).sum())
    pct_ref = 100.0 * b_ref / len(disc)

    rank_maxz = disc["Worst_Context_Z"].rank(ascending=False, method="first")
    rank_gtol = disc["Global_Immune_Avg"].rank(ascending=False, method="first")
    rank_sd = disc[contexts].std(axis=1, ddof=0).rank(ascending=False, method="first")

    b_grid = np.arange(50, 1201, dtype=int)
    rules = [
        (rank_maxz, "Max-Z", CT["context"], "-", 1.35, 5, True),
        (rank_gtol, "Global (tol.)", COL_GLOBAL_TOL, "--", 1.00, 4, False),
        (rank_sd, "Context SD", COL_CONTEXT_SD, "-.", 1.05, 4, False),
    ]

    table_rows: list[tuple[str, str, str, float, str, str, bool]] = []
    for r_ser, r_name, r_col, r_ls, r_lw, r_zo, is_bold in rules:
        r_risk_arr = r_ser.loc[risk10].to_numpy()[:, None]
        r_clin_arr = r_ser.loc[clin17].to_numpy()[:, None]
        rec_curve = (r_risk_arr <= b_grid[None, :]).sum(axis=0)
        cln_curve = (r_clin_arr <= b_grid[None, :]).sum(axis=0)

        if r_name == "Max-Z":
            # Verify exact integer step transitions from data
            if int(rec_curve[b_grid == 341][0]) != 7 or int(rec_curve[b_grid == 342][0]) != 8:
                raise AssertionError("Max-Z risk step at B = 342 mismatch")
            if int(rec_curve[b_grid == 618][0]) != 8 or int(rec_curve[b_grid == 619][0]) != 9:
                raise AssertionError("Max-Z risk step at B = 619 mismatch")

        ax_b_top.step(b_grid, rec_curve, where="post", color=r_col, ls=r_ls, lw=r_lw, zorder=r_zo)
        ax_b_bot.step(b_grid, cln_curve, where="post", color=r_col, ls=r_ls, lw=r_lw, zorder=r_zo)

        rec_at_ref = int((r_ser.loc[risk10] <= b_ref).sum())
        cln_at_ref = int((r_ser.loc[clin17] <= b_ref).sum())
        table_rows.append(
            (r_name, r_col, r_ls, r_lw, f"{rec_at_ref}/{n_risk_tot}", f"{cln_at_ref}/{n_clin_tot}", is_bold)
        )

    # Compact 3-row legend + B = 681 table above step plots
    ax_btbl.set_xlim(0.0, 1.0)
    ax_btbl.set_ylim(0.0, 4.35)
    ax_btbl.axis("off")

    ax_btbl.plot([0.0, 1.0], [4.25, 4.25], color=INK, lw=0.65)
    ax_btbl.plot([0.0, 1.0], [3.15, 3.15], color=LINE_GREY, lw=0.50)
    ax_btbl.plot([0.0, 1.0], [0.10, 0.10], color=INK, lw=0.65)

    ax_btbl.text(0.01, 3.68, f"Method at B = {b_ref}", ha="left", va="center", fontsize=spec.tick, color=INK)
    ax_btbl.text(0.57, 3.68, "Risks recalled", ha="right", va="center", fontsize=spec.tick, color=INK)
    ax_btbl.text(0.99, 3.68, "Clinical references flagged", ha="right", va="center", fontsize=spec.tick, color=INK)

    row_ys = [2.52, 1.56, 0.60]
    for y_row, (r_name, r_col, r_ls, r_lw, rec_str, cln_str, is_bold) in zip(row_ys, table_rows):
        ax_btbl.plot([0.01, 0.095], [y_row, y_row], color=r_col, ls=r_ls, lw=r_lw + 0.2)
        fw = "bold" if is_bold else "normal"
        tc = INK if is_bold else TEXT_SOFT
        ax_btbl.text(0.115, y_row, r_name, ha="left", va="center", fontsize=spec.tick, fontweight=fw, color=tc)
        ax_btbl.text(0.57, y_row, rec_str, ha="right", va="center", fontsize=spec.tick, fontweight=fw, color=tc)
        ax_btbl.text(0.99, y_row, cln_str, ha="right", va="center", fontsize=spec.tick, fontweight=fw, color=tc)

    # Shared vertical dashed line at B = 681, labelled ONLY ONCE
    reference_line(ax_b_top, "vline", value=b_ref, color=INK, lw=0.75, ls="--")
    reference_line(ax_b_bot, "vline", value=b_ref, color=INK, lw=0.75, ls="--")
    ax_b_top.text(
        b_ref + 20, 6.1,
        f"B = {b_ref} ({pct_ref:.2f}%)",
        ha="left", va="center", fontsize=spec.tick, color=INK,
    )
    ax_b_bot.text(
        105, 0.45,
        "Max-Z and Global = 0",
        ha="left", va="bottom", fontsize=spec.tick, color=TEXT_SOFT,
    )

    ax_b_top.set_ylim(-0.6, 10.9)
    ax_b_top.set_yticks([0, 2, 4, 6, 8, 10])
    ax_b_top.set_ylabel("Risks recalled")
    ax_b_top.tick_params(labelbottom=False)
    clean_axes(ax_b_top, grid_axis="y")

    ax_b_bot.set_xlim(40, 1215)
    ax_b_bot.set_xticks([200, 400, 600, 800, 1000, 1200])
    ax_b_bot.set_ylim(-0.55, 6.8)
    ax_b_bot.set_yticks([0, 2, 4, 6])
    ax_b_bot.set_ylabel("Clinical references flagged")
    ax_b_bot.set_xlabel("Genome-wide review budget B (flagged genes)")
    clean_axes(ax_b_bot, grid_axis="y")

    # ------------------------------------------------------------------
    # Panel c: 10 risk genes across 6 pathways, threshold behind points,
    # right-aligned count column, and outside legend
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

    # Draw Z = +2.5 dashed line strictly BEHIND points (zorder = 1) so KEAP1 (+2.55) is unobstructed
    ax_c.axvline(z_thresh, color=CT["risk"], ls="--", lw=0.75, zorder=1)
    ax_c.text(
        z_thresh, 1.01,
        f"Z = +{z_thresh:.1f}",
        transform=ax_c.get_xaxis_transform(),
        ha="center", va="bottom", fontsize=spec.tick, color=CT["risk"],
    )

    gene_offsets = {
        "TAP2":   (-0.18, -0.28, -0.08, "right"),
        "TAPBP":  ( 0.20,  0.28,  0.10, "left"),
        "B2M":    (-0.08,  0.00, -0.26, "center"),
        "IFNGR1": ( 0.02,  0.00, -0.26, "center"),
        "JAK2":   ( 0.20, -0.28,  0.08, "right"),
        "JAK1":   (-0.14,  0.00, -0.26, "center"),
        "CD58":   ( 0.00,  0.38,  0.00, "left"),
        "PTEN":   ( 0.00,  0.38,  0.00, "left"),
        "KEAP1":  ( 0.00,  0.38,  0.00, "left"),
        "STK11":  ( 0.00,  0.90,  0.00, "left"),
    }

    col_x_right = 18.7
    for i, r_cl in clust.iterrows():
        g_list = sorted(r_cl["genes"].split("|"), key=lambda g: float(disc.loc[g, "Worst_Context_Z"]))
        z_vals = [float(disc.loc[g, "Worst_Context_Z"]) for g in g_list]
        ax_c.plot([0.0, max(z_vals)], [i, i], color=FAINT_GREY, lw=0.75, zorder=2)

        for g_sym, zv in zip(g_list, z_vals):
            dy_c, dx_t, dy_t, ha_t = gene_offsets[g_sym]
            is_qc = g_sym in qc_anchors
            m_col = CT["context"] if zv >= z_thresh else CT["model"]
            if is_qc:
                ax_c.scatter([zv], [i + dy_c], s=22, marker="^", facecolor="white", edgecolor=m_col, linewidths=0.95, zorder=5)
            else:
                ax_c.scatter([zv], [i + dy_c], s=20, marker="o", color=m_col, edgecolors="white", linewidths=0.35, zorder=5)

            if g_sym == "KEAP1":
                lbl_g = f"KEAP1 {zv:+.2f}"
                t_col = INK
                x_txt = zv + dx_t
            elif g_sym == "STK11":
                lbl_g = f"STK11 {zv:+.2f} · TSG flag"
                t_col = CT["model"]
                x_txt = max(zv, z_thresh) + 0.35
            else:
                lbl_g = g_sym
                t_col = TEXT_SOFT
                x_txt = zv + dx_t

            ax_c.text(
                x_txt, i + dy_c + dy_t, lbl_g,
                ha=ha_t, va="center", fontsize=spec.tick, color=t_col,
            )

        # Right-aligned recall-count column across all 6 pathways
        cnt_col = CT["context"] if bool(r_cl["recalled_any"]) else CT["model"]
        ax_c.text(
            col_x_right, i, str(r_cl["recalled_count"]),
            ha="right", va="center", fontsize=spec.tick, color=cnt_col,
        )

    n_qc_tot = len(qc_anchors)
    n_qc_rec = int((disc.loc[sorted(qc_anchors), "Worst_Context_Z"] >= z_thresh).sum())
    non_qc_genes = sorted(set(risk10) - qc_anchors)
    n_nonqc_rec = int((disc.loc[non_qc_genes, "Worst_Context_Z"] >= z_thresh).sum())

    ax_cleg.axis("off")
    p_nonqc = ax_c.scatter([], [], s=18, marker="o", color=CT["context"])
    p_qc = ax_c.scatter([], [], s=18, marker="^", facecolor="white", edgecolor=CT["context"], linewidths=0.95)
    ax_cleg.legend(
        handles=[p_nonqc, p_qc],
        labels=[f"Non-QC risk ({n_nonqc_rec}/{len(non_qc_genes)})", f"Direction-QC anchor ({n_qc_rec}/{n_qc_tot})"],
        loc="center left",
        ncol=2,
        frameon=False,
        columnspacing=0.9,
        handletextpad=0.3,
        borderaxespad=0.0,
    )

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(c_labels)
    ax_c.set_ylim(-0.58, len(yc) - 0.35)
    ax_c.invert_yaxis()
    ax_c.set_xlim(-0.4, 19.3)
    ax_c.set_xlabel("Worst-context resistance Z (Max-Z)")
    clean_axes(ax_c, grid_axis="x")

    # ------------------------------------------------------------------
    # Panel d: 17 clinical-reference six-context Z spans, outside top legend,
    # direct -2.5 / +2.5 labels, and two concise stratum counts
    # ------------------------------------------------------------------
    p17 = pos17.sort_values("Best_Context_Z", ascending=True).reset_index(drop=True)
    yd = np.arange(len(p17))
    n_min_act = int((p17["Best_Context_Z"] <= -z_thresh).sum())
    n_all_sub = int(((p17["Best_Context_Z"] > -z_thresh) & (p17["Worst_Context_Z"] < z_thresh)).sum())

    state_bands(ax_d, [(-z_thresh, z_thresh)], color=FAINT_GREY, alpha=0.16, orient="x")
    reference_line(ax_d, "vline", value=-z_thresh, color=CT["context"], lw=0.65, ls="--")
    reference_line(ax_d, "vline", value=z_thresh, color=CT["risk"], lw=0.75, ls="--")
    reference_line(ax_d, "hline", value=n_min_act - 0.5, color=LINE_GREY, lw=0.55, ls=":")

    for i, r in p17.iterrows():
        act_t = r["Best_Context_Z"] <= -z_thresh
        lc = CT["context"] if act_t else LINE_GREY
        ax_d.plot([r["Best_Context_Z"], r["Worst_Context_Z"]], [i, i], color=lc, lw=0.85, zorder=2)
        ax_d.scatter([r["Best_Context_Z"]], [i], color=lc, s=12, edgecolors="white", linewidths=0.2, zorder=3)
        ax_d.scatter([r["Worst_Context_Z"]], [i], color=INK, s=12, marker="D", edgecolors="white", linewidths=0.2, zorder=4)

    # Direct threshold labels on -2.5 and +2.5 vertical lines (above axis top)
    ax_d.text(
        -z_thresh, 1.01, f"−{z_thresh:.1f}",
        transform=ax_d.get_xaxis_transform(),
        ha="center", va="bottom", fontsize=spec.tick, color=CT["context"],
    )
    ax_d.text(
        z_thresh, 1.01, f"+{z_thresh:.1f}",
        transform=ax_d.get_xaxis_transform(),
        ha="center", va="bottom", fontsize=spec.tick, color=CT["risk"],
    )

    # Two concise stratum labels
    ax_d.text(
        -12.8, 3.25,
        f"Min-Z ≤ −{z_thresh:.1f} ({n_min_act}/{n_clin_tot})",
        ha="left", va="center", fontsize=spec.tick, color=CT["context"],
    )
    ax_d.text(
        -12.8, 10.8,
        f"All |Z| < {z_thresh:.1f} ({n_all_sub}/{n_clin_tot})",
        ha="left", va="center", fontsize=spec.tick, color=TEXT_SOFT,
    )

    ax_dleg.axis("off")
    p_min = ax_d.scatter([], [], s=14, marker="o", color=CT["context"])
    p_max = ax_d.scatter([], [], s=14, marker="D", color=INK)
    ax_dleg.legend(
        handles=[p_min, p_max],
        labels=["Min-Z (most sensitizing)", "Max-Z (most resistant)"],
        loc="center left",
        ncol=2,
        frameon=False,
        columnspacing=1.0,
        handletextpad=0.35,
        borderaxespad=0.0,
    )

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(p17["gene"])
    ax_d.set_ylim(-0.68, len(yd) - 0.35)
    ax_d.invert_yaxis()
    ax_d.set_xlim(-13.3, 3.6)
    ax_d.set_xlabel("Six-context robust Z span")
    clean_axes(ax_d, grid_axis="x")

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.96))
    # Align `c` with `a`'s left tight edge and `b`/`d` with `ax_b_top`/`ax_d`'s left tight edge
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    mm_per_px = 25.4 / fig.dpi
    x_left_col = min(ax_a.get_tightbbox(renderer).x0, ax_c.get_tightbbox(renderer).x0) * mm_per_px
    x_right_col = min(ax_b_top.get_tightbbox(renderer).x0, ax_d.get_tightbbox(renderer).x0) * mm_per_px
    fig_w_mm = fig.get_size_inches()[0] * 25.4
    # Place invisible zero-ink anchors on `ax_cleg`, `ax_btbl`, `ax_dleg` so `label_panels` snaps columns cleanly
    for ax_hdr, x_target_mm in [(ax_cleg, x_left_col), (ax_btbl, x_right_col), (ax_dleg, x_right_col)]:
        pos = ax_hdr.get_position()
        rel_x = (x_target_mm / fig_w_mm - pos.x0) / max(pos.width, 1e-6)
        ax_hdr.plot([rel_x], [0.5], transform=ax_hdr.transAxes, alpha=0.0)
    label_panels(fig, [ax_a, ax_btbl, ax_cleg, ax_dleg], col_tol_mm=18.0)
    export_1to1("Fig5_v2", fig, spec)


if __name__ == "__main__":
    make_fig5_v2()
