"""Figure 6 (180 x 142 mm, 1:1 double-column — Manuscript §2.5):
Decoupled multi-dimensional risk triage intercepts resistance pathways under equal
review budgets and resolves clinical-reference sub-threshold signal visibility.

Panels:
  a: Stratified Top-25 vs Ranks 26-100 mirrored bars around zero across fixed
    METHOD_ORDER, directly exposing RRA's 4 independent tumor-risk drivers inside
    its Top-25 (7/10 in Top-100; 11/24 total) vs 0 in Core/Global Top-25.
  b (Hero): Exact integer right-continuous review-budget step curves (B = 50..1,200)
    with embedded B = 681 summary table and Bidirectional-flip (B = 112) operating
    point across both tumor-risk recall (/10) and aligned clinical flags (/17).
  c: Gene-resolved all-6-context robust-Z spans across all 10 independent tumor-risk
    drivers grouped by 6 biological pathway clusters — visibly explaining why RRA
    admits NK-sensitizing / CTL-resistant MHC-I & JAK genes and how OncoKB TSG
    intercepts STK11 (+1.89).
  d: All-6-context robust-Z profiles across all 17 aligned independent clinical
    reference targets, separating 5 screen-active high-variance sensitizers
    (protected by Max-Z, penalized by Context SD) from 12 sub-threshold targets.
"""

from __future__ import annotations

import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

from theme_v5 import (
    FAINT_GREY,
    FILL_GREY,
    INK,
    LINE_GREY,
    METHOD_ORDER,
    PAL,
    RISK_TINT,
    TEXT_SOFT,
    T_CLEAN,
    VAL_TINT,
    clean_axes,
    export_v5,
    label_panels,
    lighten,
    new_figure,
    reference_line,
)
from nature_panels import state_bands


def make_fig6():
    fig, spec = new_figure("double", height_mm=142, preset="journal", constrained=True)
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.10, 1.18],
        width_ratios=[0.95, 1.15],
    )
    ax_a = fig.add_subplot(gs[0, 0])

    # Hero Panel b: compact 3-row table + 2 stacked shared-B step plots
    gs_b = gs[0, 1].subgridspec(3, 1, height_ratios=[0.46, 1.00, 0.90], hspace=0.10)
    ax_btbl = fig.add_subplot(gs_b[0, 0])
    ax_b_top = fig.add_subplot(gs_b[1, 0])
    ax_b_bot = fig.add_subplot(gs_b[2, 0], sharex=ax_b_top)

    # Bottom row: matching header legend strips above gene-resolved Panels c (10 risks) & d (17 clinical)
    gs_c = gs[1, 0].subgridspec(2, 1, height_ratios=[0.07, 1.0])
    ax_cleg = fig.add_subplot(gs_c[0, 0])
    ax_c = fig.add_subplot(gs_c[1, 0])

    gs_d = gs[1, 1].subgridspec(2, 1, height_ratios=[0.07, 1.0])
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

    # ==================================================================
    # PANEL A: Stratified Top-25 / Top-26-100 Mirrored Bars around Zero
    # ==================================================================
    pos100 = ind_all.loc[METHOD_ORDER, "top100_pos_total"].to_numpy(dtype=float)
    risk25 = np.array([int((disc.loc[risk10, m] <= 25).sum()) for m in METHOD_ORDER], dtype=float)
    risk100 = np.array([int((disc.loc[risk10, m] <= 100).sum()) for m in METHOD_ORDER], dtype=float)
    risk_rest = risk100 - risk25

    ya = np.arange(len(METHOD_ORDER))
    # Right side: Recovered independent positives (/60)
    ax_a.barh(ya, pos100, height=0.46, color=PAL["core"], alpha=0.88, edgecolor="white", lw=0.3, zorder=3,
              label="Positives (1–100)")
    # Left side: Stratified Top 1-25 (dark brick-red) + Ranks 26-100 (pale brick-red) risks (/10)
    ax_a.barh(ya, -risk25, height=0.46, color=PAL["risk"], edgecolor="white", lw=0.3, zorder=4,
              label="Risks in Top-25")
    ax_a.barh(ya, -risk_rest, left=-risk25, height=0.46, color=lighten(PAL["risk"], 0.42), edgecolor="white", lw=0.3, zorder=3,
              label="Risks in 26–100")
    reference_line(ax_a, "vline", value=0.0, color=INK, lw=0.8, ls="-")

    for i in range(len(ya)):
        ax_a.text(pos100[i] + 0.55, ya[i], f"{int(pos100[i])}", va="center", ha="left", fontsize=spec.tick, color=PAL["core"], fontweight="bold")
        r_tot = int(risk100[i])
        r_25 = int(risk25[i])
        lbl_r = f"{r_tot} ({r_25} in Top-25)" if r_25 > 0 else (f"{r_tot} (#64)" if r_tot == 1 else "0")
        ax_a.text(-risk100[i] - 0.55, ya[i], lbl_r, va="center", ha="right", fontsize=5.7,
                  fontweight="bold" if r_tot >= 5 else "normal", color=PAL["risk"] if r_tot > 0 else TEXT_SOFT)

    ax_a.text(-0.5, -0.82, "← Admitted risks (/10)", ha="right", va="bottom", fontsize=5.8, fontweight="bold", color=PAL["risk"])
    ax_a.text(0.6, -0.82, "Recovered positives (/60) →", ha="left", va="bottom", fontsize=5.8, fontweight="bold", color=PAL["core"])

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(METHOD_ORDER)
    ax_a.set_ylim(-1.22, len(ya) - 0.35)
    ax_a.invert_yaxis()
    ax_a.set_xlim(-17.8, 21.5)
    ax_a.set_xticks([-15, -10, -5, 0, 5, 10, 15, 20])
    ax_a.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{int(abs(x))}"))
    ax_a.set_xlabel("Candidates in discovery Top-100 (count)")
    ax_a.legend(frameon=False, loc="lower left", fontsize=5.4, handlelength=1.1, handletextpad=0.3, borderaxespad=0.1)
    clean_axes(ax_a, grid_axis="x")

    # ==================================================================
    # PANEL B: Exact Right-Continuous Review-Budget Step Curves + B=681 Table
    # ==================================================================
    z_thresh = 2.5
    b_ref = int((disc["Worst_Context_Z"] >= z_thresh).sum())
    assert b_ref == 681
    pct_ref = 100.0 * b_ref / len(disc)

    rank_maxz = disc["Worst_Context_Z"].rank(ascending=False, method="first")
    rank_gtol = disc["Global_Immune_Avg"].rank(ascending=False, method="first")
    rank_sd = disc[contexts].std(axis=1, ddof=0).rank(ascending=False, method="first")

    b_grid = np.arange(50, 1201, dtype=int)
    rules = [
        (rank_maxz, "Max-Z (worst ctx)", PAL["core"],   "-",  1.40, 5, True),
        (rank_gtol, "Global (tol. end)", PAL["global"], "--", 1.05, 4, False),
        (rank_sd,   "Context SD",        PAL["sd"],     "-.", 1.10, 4, False),
    ]

    table_rows = []
    for r_ser, r_name, r_col, r_ls, r_lw, r_zo, is_bold in rules:
        rec_curve = (r_ser.loc[risk10].to_numpy()[:, None] <= b_grid[None, :]).sum(axis=0)
        cln_curve = (r_ser.loc[clin17].to_numpy()[:, None] <= b_grid[None, :]).sum(axis=0)
        ax_b_top.step(b_grid, rec_curve, where="post", color=r_col, ls=r_ls, lw=r_lw, zorder=r_zo)
        ax_b_bot.step(b_grid, cln_curve, where="post", color=r_col, ls=r_ls, lw=r_lw, zorder=r_zo)
        rec_b = int((r_ser.loc[risk10] <= b_ref).sum())
        cln_b = int((r_ser.loc[clin17] <= b_ref).sum())
        table_rows.append((r_name, r_col, r_ls, r_lw, f"{rec_b}/10", f"{cln_b}/17", is_bold))

    # Top compact three-line summary table at B = 681
    ax_btbl.set_xlim(0.0, 1.0)
    ax_btbl.set_ylim(0.0, 4.35)
    ax_btbl.axis("off")
    ax_btbl.plot([0.0, 1.0], [4.25, 4.25], color=INK, lw=0.65)
    ax_btbl.plot([0.0, 1.0], [3.15, 3.15], color=LINE_GREY, lw=0.50)
    ax_btbl.plot([0.0, 1.0], [0.10, 0.10], color=INK, lw=0.65)
    ax_btbl.text(0.01, 3.68, f"Rule at B = {b_ref} ({pct_ref:.2f}%)", ha="left", va="center", fontsize=5.9, fontweight="bold", color=INK)
    ax_btbl.text(0.60, 3.68, "Risks recalled", ha="right", va="center", fontsize=5.9, fontweight="bold", color=INK)
    ax_btbl.text(0.99, 3.68, "Clinical flagged", ha="right", va="center", fontsize=5.9, fontweight="bold", color=INK)

    for y_row, (r_name, r_col, r_ls, r_lw, rec_s, cln_s, is_b) in zip([2.52, 1.56, 0.60], table_rows):
        ax_btbl.plot([0.01, 0.09], [y_row, y_row], color=r_col, ls=r_ls, lw=r_lw + 0.2)
        fw = "bold" if is_b else "normal"
        tc = INK if is_b else TEXT_SOFT
        ax_btbl.text(0.11, y_row, r_name, ha="left", va="center", fontsize=5.8, fontweight=fw, color=tc)
        ax_btbl.text(0.60, y_row, rec_s, ha="right", va="center", fontsize=5.8, fontweight=fw, color=tc)
        ax_btbl.text(0.99, y_row, cln_s, ha="right", va="center", fontsize=5.8, fontweight=fw, color=tc)

    # Vertical dashed B = 681 operating line + Bidirectional flip (B = 112: 7/10, 0/17) point
    reference_line(ax_b_top, "vline", value=b_ref, color=INK, lw=0.8, ls="--")
    reference_line(ax_b_bot, "vline", value=b_ref, color=INK, lw=0.8, ls="--")
    ax_b_top.scatter([b_ref], [9], s=26, facecolor=PAL["core"], edgecolor=INK, linewidths=0.8, zorder=7)
    ax_b_bot.scatter([b_ref], [0], s=26, facecolor=PAL["core"], edgecolor=INK, linewidths=0.8, zorder=7)

    # Bidirectional flip reference operating point (B = 112, 7/10 risks, 0/17 clinical, 102.7x)
    ax_b_top.scatter([112], [7], s=22, marker="D", facecolor="white", edgecolor=PAL["risk"], linewidths=0.9, zorder=7)
    ax_b_top.annotate("Bidir. flip (B=112: 7/10)", xy=(112, 7), xytext=(155, 5.2), fontsize=5.5, color=PAL["risk"],
                      arrowprops=dict(arrowstyle="-", lw=0.45, color=PAL["risk"], shrinkA=1, shrinkB=2))
    ax_b_top.text(b_ref + 18, 8.8, "B = 681 (9/10; 21.7×)", ha="left", va="top", fontsize=5.7, fontweight="bold", color=PAL["core"])
    ax_b_bot.text(100, 0.45, "Max-Z & Global = 0/17", ha="left", va="bottom", fontsize=5.6, color=TEXT_SOFT)

    ax_b_top.set_ylim(-0.6, 10.9)
    ax_b_top.set_yticks([0, 2, 4, 6, 8, 10])
    ax_b_top.set_ylabel("Risks (/10)")
    ax_b_top.tick_params(labelbottom=False)
    clean_axes(ax_b_top, grid_axis="y")

    ax_b_bot.set_xlim(40, 1215)
    ax_b_bot.set_xticks([200, 400, 681, 950, 1200])
    ax_b_bot.set_ylim(-0.6, 6.8)
    ax_b_bot.set_yticks([0, 2, 4, 6])
    ax_b_bot.set_ylabel("Clinical (/17)")
    ax_b_bot.set_xlabel("Genome-wide review budget B (flagged genes)")
    clean_axes(ax_b_bot, grid_axis="y")

    # ==================================================================
    # PANEL C: Gene-Resolved All-6-Context Z Spans Across 10 Risk Drivers
    # ==================================================================
    qc_anchors = {"B2M", "IFNGR1", "JAK1"}
    gene_rows_c = [
        ("B2M",    "MHC-I"),
        ("TAPBP",  "MHC-I"),
        ("TAP2",   "MHC-I"),
        ("JAK1",   "IFNγR"),
        ("JAK2",   "IFNγR"),
        ("IFNGR1", "IFNγR"),
        ("CD58",   "adhesion"),
        ("PTEN",   "PI3K TSG"),
        ("KEAP1",  "NRF2"),
        ("STK11",  "LKB1 TSG"),
    ]
    yc = np.arange(len(gene_rows_c), dtype=float)

    state_bands(ax_c, [(-z_thresh, z_thresh)], color=FILL_GREY, alpha=0.85, orient="x")
    reference_line(ax_c, "vline", value=0.0, color=FAINT_GREY, lw=0.5, ls="-")
    ax_c.axvline(z_thresh, color=PAL["risk"], ls="--", lw=0.8, zorder=1)
    ax_c.text(z_thresh, 1.01, "+2.5", transform=ax_c.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.7, color=PAL["risk"], fontweight="bold")

    # Alternating subtle pathway-cluster separators
    for y_sep in (2.5, 5.5, 6.5, 7.5, 8.5):
        ax_c.axhline(y_sep, color="#E4E8EE", lw=0.5, zorder=1)

    for i, (g_sym, p_short) in enumerate(gene_rows_c):
        z6 = disc.loc[g_sym, contexts].dropna().to_numpy(dtype=float)
        z_min, z_max = float(z6.min()), float(z6.max())
        recalled = z_max >= z_thresh
        c_main = PAL["core"] if recalled else PAL["model"]

        ax_c.plot([z_min, z_max], [i, i], color=LINE_GREY if recalled else PAL["model"], lw=0.85, zorder=2)
        # Plot all 5 non-maximum context dots so cross-context polarity flips (e.g. NK < 0 vs CTL > +12) are visible!
        other_z = z6[z6 < z_max - 1e-9]
        neg_z = other_z[other_z <= -2.0]
        mid_z = other_z[other_z > -2.0]
        if mid_z.size:
            ax_c.scatter(mid_z, np.full(mid_z.size, i), s=9, color=FAINT_GREY, edgecolors="white", linewidths=0.2, zorder=3)
        if neg_z.size:
            ax_c.scatter(neg_z, np.full(neg_z.size, i), s=11, color=PAL["global"], edgecolors="white", linewidths=0.2, zorder=4)

        # Highlight Max-Z endpoint (triangle = QC anchor, circle = non-QC independent risk)
        if g_sym in qc_anchors:
            ax_c.scatter([z_max], [i], s=24, marker="^", facecolor="white", edgecolor=c_main, linewidths=1.0, zorder=5)
        else:
            ax_c.scatter([z_max], [i], s=22, marker="o", color=c_main, edgecolors="white", linewidths=0.3, zorder=5)

        if g_sym == "STK11":
            ax_c.text(z_max + 0.85, i, "+1.89 → OncoKB TSG", ha="left", va="center", fontsize=5.5, fontweight="bold", color=PAL["model"])
        elif g_sym == "KEAP1":
            ax_c.text(z_max + 0.45, i, "+2.55", ha="left", va="center", fontsize=5.4, color=INK)

    ax_cleg.axis("off")
    h_nonqc = ax_c.scatter([], [], s=18, marker="o", color=PAL["core"])
    h_qc = ax_c.scatter([], [], s=18, marker="^", facecolor="white", edgecolor=PAL["core"], linewidths=1.0)
    h_sens = ax_c.scatter([], [], s=12, marker="o", color=PAL["global"])
    ax_cleg.legend(
        handles=[h_nonqc, h_qc, h_sens],
        labels=["Non-QC Max-Z (6/7)", "QC anchor (3/3)", "Ctx Z ≤ −2"],
        loc="lower left", ncol=3, frameon=False, columnspacing=0.65, handletextpad=0.25, borderaxespad=0.0, fontsize=5.5,
    )

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([f"{g} ({p})" for g, p in gene_rows_c])
    ax_c.set_ylim(-0.6, len(yc) - 0.35)
    ax_c.invert_yaxis()
    ax_c.set_xlim(-23.2, 18.2)
    ax_c.set_xticks([-20, -10, 0, 10])
    ax_c.set_xlabel("All 6 contexts robust Z (span to Max-Z)")
    clean_axes(ax_c, grid_axis="x")

    # ==================================================================
    # PANEL D: All-6-Context Z Profiles Across 17 Aligned Independent Clinical Targets
    # ==================================================================
    p17 = pos17.sort_values("Best_Context_Z", ascending=True).reset_index(drop=True)
    yd = np.arange(len(p17), dtype=float)
    n_act = int((p17["Best_Context_Z"] <= -z_thresh).sum())
    assert n_act == 5

    state_bands(ax_d, [(-z_thresh, z_thresh)], color=FILL_GREY, alpha=0.88, orient="x")
    reference_line(ax_d, "vline", value=-z_thresh, color=PAL["core"], lw=0.7, ls="--")
    reference_line(ax_d, "vline", value=z_thresh, color=PAL["risk"], lw=0.75, ls="--")
    reference_line(ax_d, "vline", value=0.0, color=FAINT_GREY, lw=0.45, ls="-")
    reference_line(ax_d, "hline", value=n_act - 0.5, color=LINE_GREY, lw=0.6, ls=":")

    for i, r in p17.iterrows():
        g_sym = r["gene"]
        z6 = disc.loc[g_sym, contexts].dropna().to_numpy(dtype=float)
        z_lo, z_hi = float(r["Best_Context_Z"]), float(r["Worst_Context_Z"])
        is_act = z_lo <= -z_thresh
        lc = PAL["core"] if is_act else LINE_GREY

        ax_d.plot([z_lo, z_hi], [i, i], color=lc, lw=0.8, zorder=2)
        # Intermediate 4 context dots
        mid_mask = (z6 > z_lo + 1e-9) & (z6 < z_hi - 1e-9)
        if mid_mask.any():
            ax_d.scatter(z6[mid_mask], np.full(int(mid_mask.sum()), i), s=7, color=FAINT_GREY, alpha=0.85, edgecolors="none", zorder=3)
        ax_d.scatter([z_lo], [i], s=13, color=lc, edgecolors="white", linewidths=0.22, zorder=4)
        ax_d.scatter([z_hi], [i], s=13, marker="D", color=INK, edgecolors="white", linewidths=0.22, zorder=5)

    ax_d.text(-z_thresh, 1.01, "−2.5", transform=ax_d.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.7, color=PAL["core"], fontweight="bold")
    ax_d.text(z_thresh, 1.01, "+2.5", transform=ax_d.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.7, color=PAL["risk"], fontweight="bold")

    ax_d.text(-12.9, 3.2, "Active sensitizers: 5/17\n(SD-flagged; 0/5 by Max-Z)", ha="left", va="center",
              fontsize=5.5, color=PAL["core"], fontweight="bold", linespacing=1.18)
    ax_d.text(-12.9, 11.2, "All 6 contexts sub-threshold:\n|Z| < 2.5: 12/17\n|Z| < 2.0: 9/17 · < 1.5: 3/17",
              ha="left", va="center", fontsize=5.4, color=TEXT_SOFT, linespacing=1.22)

    ax_dleg.axis("off")
    h_min = ax_d.scatter([], [], s=14, marker="o", color=PAL["core"])
    h_int = ax_d.scatter([], [], s=9, marker="o", color=FAINT_GREY)
    h_max = ax_d.scatter([], [], s=14, marker="D", color=INK)
    ax_dleg.legend(
        handles=[h_min, h_int, h_max],
        labels=["Min-Z", "Other 4 ctx", "Max-Z (< +2.5: 17/17)"],
        loc="lower left", ncol=3, frameon=False, columnspacing=0.75, handletextpad=0.25, borderaxespad=0.0, fontsize=5.5,
    )

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(p17["gene"])
    ax_d.set_ylim(-0.65, len(yd) - 0.35)
    ax_d.invert_yaxis()
    ax_d.set_xlim(-13.3, 3.5)
    ax_d.set_xlabel("Six-context robust Z profile (Min-Z to Max-Z)")
    clean_axes(ax_d, grid_axis="x")

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.96))

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    mm_per_px = 25.4 / fig.dpi
    x_left_col = min(ax_a.get_tightbbox(renderer).x0, ax_c.get_tightbbox(renderer).x0) * mm_per_px
    x_right_col = min(ax_b_top.get_tightbbox(renderer).x0, ax_d.get_tightbbox(renderer).x0) * mm_per_px
    fig_w_mm = fig.get_size_inches()[0] * 25.4
    for ax_hdr, x_target_mm in [(ax_cleg, x_left_col), (ax_btbl, x_right_col), (ax_dleg, x_right_col)]:
        pos = ax_hdr.get_position()
        rel_x = (x_target_mm / fig_w_mm - pos.x0) / max(pos.width, 1e-6)
        ax_hdr.plot([rel_x], [0.5], transform=ax_hdr.transAxes, alpha=0.0)
    label_panels(fig, [ax_a, ax_btbl, ax_cleg, ax_dleg], col_tol_mm=18.0)
    export_v5("Fig6", fig, spec)


if __name__ == "__main__":
    make_fig6()
