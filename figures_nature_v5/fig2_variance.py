"""Figure 2 (180 x 118 mm, 1:1 double-column — Manuscript §2.1):
Experimental curation, reference independence, and species stratification unmask
immune-context variance across near-orthogonal functional screens.

Panels:
  a (Hero): Dual-coupled REML variance decomposition — Left: 0-100% full variance
    composition (including residual & active n); Right: 0-19.5% structured-variance
    dot ladder overlaid with 16 leave-one-study-out jackknife perturbations (13/16).
  b: Horizontal species-by-context baseline arm architecture (37a + 16a hatched,
    no spurious line across nominal categories) coupled with Track 1 shrinkage weights w_c.
  c: Off-diagonal-focused 6x6 Spearman rank correlation matrix across n = 1,462
    complete-coverage screen-active genes (diagonal rendered as neutral identity cells).
  d: Honest two-scale de-confounding impact — Top: within-model RenCa cross-cytokine
    reversal elimination & genome-wide A1/A2 bidirectional flip reduction (no /10 hack);
    Bottom: two-step decomposition of Core Top-100 complete 6-context coverage (77->84->98).
"""

from __future__ import annotations

import matplotlib.patches as mpatches
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

from theme_v5 import (
    CACHE_DIR,
    FAINT_GREY,
    FILL_GREY,
    INK,
    LINE_GREY,
    PAL,
    TEXT_SOFT,
    T_CHER,
    T_CLEAN,
    T_HARD,
    VAL_TINT,
    balanced_diverging_cmap,
    clean_axes,
    export_v5,
    label_panels,
    lighten,
    new_figure,
    reference_line,
    shared_legend,
)


def make_fig2():
    fig, spec = new_figure("double", height_mm=118, preset="journal", constrained=True)
    outer = fig.add_gridspec(
        3, 2,
        height_ratios=[1.12, 1.08, 0.12],
        width_ratios=[1.22, 1.0],
    )

    # Panel a: Coupled 100% composition strip + 0-19.5% structured variance ladder
    gs_a = outer[0, 0].subgridspec(1, 2, width_ratios=[0.38, 1.0], wspace=0.05)
    ax_a_tot = fig.add_subplot(gs_a[0, 0])
    ax_a = fig.add_subplot(gs_a[0, 1], sharey=ax_a_tot)

    # Panel b: Coupled horizontal arm composition + Track 1 shrinkage weight share
    gs_b = outer[0, 1].subgridspec(1, 2, width_ratios=[1.15, 0.65], wspace=0.07)
    ax_b = fig.add_subplot(gs_b[0, 0])
    ax_bw = fig.add_subplot(gs_b[0, 1], sharey=ax_b)

    # Panel c: Lower-triangle 6x6 correlation matrix
    ax_c = fig.add_subplot(outer[1, 0])

    # Panel d: Two-scale curation impact (top: reversals; bottom: 6-ctx flips & 77->84->98 coverage)
    gs_d = outer[1, 1].subgridspec(2, 1, height_ratios=[1.05, 1.00])
    ax_d_top = fig.add_subplot(gs_d[0, 0])
    ax_d_bot = fig.add_subplot(gs_d[1, 0])

    ax_leg = fig.add_subplot(outer[2, :])

    # ==================================================================
    # PANEL A: REML Variance Decomposition + 16-Study LOO Stability
    # ==================================================================
    d1 = pd.read_csv(T_CLEAN / "d1_variance_parental_vs_mixed.csv", index_col="component")
    vh = pd.read_csv(T_HARD / "variance.csv").set_index("design")
    sc = pd.read_csv(T_CHER / "sensitivity_37_vs_53_comparison.csv")
    v53 = sc[(sc.section == "D1") & (sc.group == "fixed_37_complete")].set_index("metric")["v3_plus_cheruiyot_53arms"]
    loo = pd.read_csv(CACHE_DIR / "loo16_variance_37a_fixed2737.csv")

    rows_a = [
        ("Cleaned + shared NSG\n(45a, n = 3,374)",
         100 * d1.loc["VC_context", "clean_parental_45arms_active_3374"],
         100 * d1.loc["VC_model", "clean_parental_45arms_active_3374"],
         100 * d1.loc["VC_study", "clean_parental_45arms_active_3374"]),
        ("Uncleaned mixed\n(47a, n = 3,415)",
         100 * d1.loc["VC_context", "original_mixed_3415"],
         100 * d1.loc["VC_model", "original_mixed_3415"],
         100 * d1.loc["VC_study", "original_mixed_3415"]),
        ("Primary 6-context\n(37a, n = 2,737)",
         100 * vh.loc["all", "VC_context"],
         100 * vh.loc["all", "VC_model"],
         100 * vh.loc["all", "VC_study"]),
        ("Expanded 6-context\n(53a, n = 2,737)",
         100 * float(v53["VC_context"]),
         100 * float(v53["VC_model"]),
         100 * float(v53["VC_study"])),
        ("Murine-only fixed\n(22a, n = 2,737)",
         100 * vh.loc["mouse_fixed", "VC_context"],
         100 * vh.loc["mouse_fixed", "VC_model"],
         100 * vh.loc["mouse_fixed", "VC_study"]),
        ("Murine-only active\n(22a, n = 1,582)",
         100 * vh.loc["mouse_reselected", "VC_context"],
         100 * vh.loc["mouse_reselected", "VC_model"],
         100 * vh.loc["mouse_reselected", "VC_study"]),
    ]
    labels_a = [r[0] for r in rows_a]
    v_ctx = np.array([r[1] for r in rows_a])
    v_mod = np.array([r[2] for r in rows_a])
    v_stu = np.array([r[3] for r in rows_a])
    v_res = 100.0 - (v_ctx + v_mod + v_stu)
    ya = np.arange(len(rows_a))

    # Highlight primary 37a row across both coupled sub-panels
    for ax_sub in (ax_a_tot, ax_a):
        ax_sub.axhspan(2 - 0.42, 2 + 0.42, color=VAL_TINT, alpha=0.75, zorder=0, lw=0)

    # Left: 100% stacked horizontal composition bar (Context + Model + Study + Residual)
    left_acc = np.zeros(len(ya))
    for arr_comp, col_comp, lbl_comp in [
        (v_ctx, PAL["core"], "_nolegend_"),
        (v_mod, PAL["model"], "_nolegend_"),
        (v_stu, PAL["study"], "_nolegend_"),
        (v_res, "#E2E6EC", "Residual variance"),
    ]:
        ax_a_tot.barh(ya, arr_comp, left=left_acc, height=0.56, color=col_comp,
                      edgecolor="white", linewidth=0.25, zorder=2, label=lbl_comp)
        left_acc += arr_comp

    ax_a_tot.set_yticks(ya)
    ax_a_tot.set_yticklabels(labels_a)
    ax_a_tot.invert_yaxis()
    ax_a_tot.set_xlim(0, 100)
    ax_a_tot.set_xticks([0, 50, 100])
    ax_a_tot.set_xlabel("Total (%)")
    clean_axes(ax_a_tot, grid_axis="x")

    # Right: 0-19.5% structured variance dot-ladder + 16-fold LOO perturbation cloud on row 2
    reference_line(ax_a, "vline", value=v_ctx[2], color=PAL["core"], lw=0.75, ls="--")
    for i in range(len(ya)):
        lo_i = min(v_ctx[i], v_mod[i], v_stu[i])
        hi_i = max(v_ctx[i], v_mod[i], v_stu[i])
        ax_a.plot([lo_i, hi_i], [ya[i], ya[i]], color=FAINT_GREY, lw=0.85, zorder=2)

    # Overlay 16 leave-one-study-out context & model variance dots slightly below row 2 (y = 2.24)
    loo_ctx = 100.0 * loo["VC_context"].to_numpy()
    loo_mod = 100.0 * loo["VC_model"].to_numpy()
    n_loo_win = int((loo_ctx > loo_mod).sum())
    assert n_loo_win == 13
    ax_a.scatter(loo_ctx, np.full(loo_ctx.size, 2.24), s=7, color=PAL["core"], alpha=0.38, edgecolors="none", zorder=3)
    ax_a.scatter(loo_mod, np.full(loo_mod.size, 2.24), s=7, marker="s", color=PAL["model"], alpha=0.35, edgecolors="none", zorder=3)

    ax_a.scatter(v_stu, ya, s=19, marker="^", facecolor="white", edgecolor=PAL["study"], linewidths=0.9, zorder=4, label="Study batch (REML)")
    ax_a.scatter(v_mod, ya, s=18, marker="s", color=PAL["model"], edgecolors="white", linewidths=0.3, zorder=5, label="Cell model (REML)")
    ax_a.scatter(v_ctx, ya, s=25, marker="o", color=PAL["core"], edgecolors="white", linewidths=0.35, zorder=6, label="Immune context (REML)")

    for i, cv in enumerate(v_ctx):
        if i == 2:
            ax_a.text(cv + 0.45, ya[i] - 0.16, f"{cv:.2f}% (13/16 LOO)", fontsize=spec.tick, ha="left", va="center", color=PAL["core"], fontweight="bold")
        elif i == 3:
            ax_a.text(cv - 0.42, ya[i] - 0.12, f"{cv:.1f}%", fontsize=spec.tick, ha="right", va="center", color=PAL["core"])
        else:
            ax_a.text(cv + 0.45, ya[i] - 0.12, f"{cv:.1f}%", fontsize=spec.tick, ha="left", va="center", color=PAL["core"])

    ax_a.set_xlim(-0.6, 19.8)
    ax_a.set_xticks([0, 5, 10, 15])
    ax_a.set_xlabel("Structured variance (% of total)")
    ax_a.tick_params(labelleft=False)
    clean_axes(ax_a, grid_axis="x")

    # ==================================================================
    # PANEL B: Horizontal Species × Context Arms + Shrinkage Weights w_c
    # ==================================================================
    arms = pd.read_csv(T_CLEAN / "parental_arms.csv")
    weights = pd.read_csv(T_CLEAN / "v4_context_weights.csv").set_index("context")["context_weight"]

    ctx_order = [
        "CTL_Coculture",
        "InVivo_WT_Immune",
        "CAR-T_Coculture",
        "NK_Coculture",
        "Cytokine_IFNg",
        "Cytokine_TNFa",
    ]
    ctx_short = ["CTL", "In vivo", "CAR-T", "NK", r"IFN$\gamma$", r"TNF$\alpha$"]
    arms37 = arms[arms.context.isin(ctx_order)]

    m_base = np.array([int(((arms37.context == c) & (arms37.species == "Mus_musculus")).sum()) for c in ctx_order], dtype=float)
    h_base = np.array([int(((arms37.context == c) & (arms37.species == "Homo_sapiens")).sum()) for c in ctx_order], dtype=float)
    m_add = np.array([0, 0, 0, 0, 8, 8], dtype=float)
    yb = np.arange(len(ctx_order))

    ax_b.barh(yb, m_base, height=0.58, color=PAL["study"], edgecolor="white", lw=0.3, zorder=3, label="Murine (37a primary)")
    ax_b.barh(yb, h_base, left=m_base, height=0.58, color=PAL["global"], edgecolor="white", lw=0.3, zorder=3, label="Human (37a primary)")
    ax_b.barh(yb, m_add, left=m_base + h_base, height=0.58, color=lighten(PAL["core"], 0.62),
              edgecolor=PAL["core"], hatch="///", lw=0.45, zorder=3, label="+16 murine cytokine (53a)")

    for i in range(len(yb)):
        b37 = int(m_base[i] + h_base[i])
        b53 = int(b37 + m_add[i])
        lbl_arm = f"{b37}" if m_add[i] == 0 else f"{b37}→{b53}"
        ax_b.text(b53 + 0.35, yb[i], lbl_arm, va="center", ha="left", fontsize=spec.tick, color=TEXT_SOFT)

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(ctx_short)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 14.2)
    ax_b.set_xticks([0, 5, 10])
    ax_b.set_xlabel("Baseline arms")
    clean_axes(ax_b, grid_axis="x")

    # Coupled shrinkage weight share (%) vs 16.7% equal-weight line
    w_vals = weights.loc[ctx_order].to_numpy(dtype=float)
    w_share = 100.0 * w_vals / w_vals.sum()
    reference_line(ax_bw, "vline", value=100.0 / 6.0, color=LINE_GREY, lw=0.65, ls="--")
    ax_bw.hlines(yb, 0.0, w_share, color=PAL["core"], lw=1.2, zorder=3)
    ax_bw.scatter(w_share, yb, s=18, color=PAL["core"], edgecolors="white", linewidths=0.3, zorder=4)
    for i, ws in enumerate(w_share):
        ax_bw.text(ws + 0.7, yb[i], f"{ws:.1f}%", va="center", ha="left", fontsize=spec.tick,
                   color=PAL["risk"] if i == 5 else TEXT_SOFT)
    ax_bw.set_xlim(0, 29.5)
    ax_bw.set_xticks([0, 16.7])
    ax_bw.set_xticklabels(["0", "16.7"])
    ax_bw.set_xlabel(r"Weight $w_c$ (%)")
    ax_bw.tick_params(labelleft=False)
    clean_axes(ax_bw, grid_axis="x")

    # ==================================================================
    # PANEL C: Off-Diagonal Lower-Triangle 6x6 Spearman Matrix (n = 1,462)
    # ==================================================================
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
    assert len(act) == 1462
    corr = act.corr(method="spearman").to_numpy()

    # Mask upper triangle AND diagonal so 1.00 self-identity does not saturate [-0.4, +0.4]
    masked = np.ma.array(corr, mask=np.triu(np.ones_like(corr, dtype=bool), k=0))
    cmap_div = balanced_diverging_cmap()
    cmap_mat = cmap_div.copy()
    cmap_mat.set_bad("none")
    norm_c = ticker. ScalarFormatter  # unused placeholder
    import matplotlib.colors as mcolors
    cnorm = mcolors.TwoSlopeNorm(vmin=-0.40, vcenter=0.0, vmax=0.40)

    im = ax_c.imshow(masked, cmap=cmap_mat, norm=cnorm, aspect="equal")
    for i in range(6):
        # Neutral identity tile on diagonal
        ax_c.add_patch(mpatches.Rectangle((i - 0.5, i - 0.5), 1.0, 1.0, facecolor="#ECEFF3", edgecolor="white", lw=0.6, zorder=2))
        ax_c.text(i, i, "1.00", ha="center", va="center", fontsize=spec.tick, color=LINE_GREY, zorder=3)
        for j in range(i):
            val = corr[i, j]
            ax_c.add_patch(mpatches.Rectangle((j - 0.5, i - 0.5), 1.0, 1.0, fill=False, edgecolor="white", lw=0.6, zorder=3))
            rgba = cmap_div(cnorm(val))
            lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
            ax_c.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=spec.tick,
                      color="white" if lum < 0.48 else INK, zorder=4)

    ax_c.set_xticks(np.arange(6))
    ax_c.set_xticklabels(mat_labs, rotation=26, ha="right")
    ax_c.set_yticks(np.arange(6))
    ax_c.set_yticklabels(mat_labs)
    ax_c.set_xlim(-0.5, 5.5)
    ax_c.set_ylim(5.5, -0.5)
    for sp in ax_c.spines.values():
        sp.set_visible(False)
    ax_c.tick_params(length=2.0, width=0.5)

    cb = fig.colorbar(im, ax=ax_c, orientation="vertical", fraction=0.042, pad=0.03, aspect=20, ticks=[-0.4, -0.2, 0.0, 0.2, 0.4])
    cb.set_label(r"Spearman $\rho$ ($n = 1,462$)", fontsize=spec.tick)
    cb.ax.tick_params(labelsize=spec.tick, length=2.0, width=0.5)

    # ==================================================================
    # PANEL D: Honest Two-Scale De-confounding Gains (NO /10 scaling!)
    # ==================================================================
    # Top: Paired reversal & flip reduction (true gene counts)
    n_a1 = int((disc["r1_tier_clean"] == "A1").sum())
    n_a2 = int((disc["r1_tier_clean"] == "A2").sum())
    assert n_a1 == 22 and n_a2 == 90

    rev_items = [
        (r"RenCa CTL$\rightarrow$IFN$\gamma$ rev.", 10, 1),
        (r"RenCa CTL$\rightarrow$TNF$\alpha$ rev.", 10, 3),
        ("6-ctx flips (A1: 22, A2: 90)", 135, 112),
    ]
    yd_t = np.arange(len(rev_items))
    # Use symlog-free honest broken-scale or clean square-root/linear? Wait: 10->1, 10->3, and 135->112!
    # Even cleaner: plot percentage reduction / exact counts on a true 0-150 gene axis with direct labels,
    # OR RenCa pairs on top + 6-ctx coverage & flips below! Look: on 0..150 genes, 10->1 is 9 px wide while 135->112 is at 112..135.
    # Better yet: Top sub-panel = Within-model RenCa cross-cytokine reversals (0..12 genes, huge clarity for 10->1 and 10->3!);
    # Bottom sub-panel = Genome-wide 6-ctx flips (135 -> 112 [22 A1 + 90 A2]) AND Core Top-100 6-ctx coverage (77 -> 84 -> 98) on 0..150 genes!
    # Both 112..135 and 77..98 live naturally in the EXACT same 50..145 gene range!!
    for idx_r, (rlab, v_pre, v_cur) in enumerate(rev_items[:2]):
        ax_d_top.plot([v_pre, v_cur], [idx_r, idx_r], color=PAL["global"], lw=1.2, zorder=2)
        ax_d_top.scatter([v_pre], [idx_r], s=22, facecolor="white", edgecolor=INK, linewidths=0.85, zorder=3,
                         label="Pre-curation" if idx_r == 0 else "_nolegend_")
        ax_d_top.scatter([v_cur], [idx_r], s=24, color=PAL["global"], edgecolors="white", linewidths=0.3, zorder=4,
                         label="Curated baseline" if idx_r == 0 else "_nolegend_")
        ax_d_top.text(v_pre + 0.35, idx_r, f"{v_pre} → {v_cur}", va="center", ha="left", fontsize=spec.tick, color=INK)

    ax_d_top.set_yticks([0, 1])
    ax_d_top.set_yticklabels([r"RenCa CTL$\rightarrow$IFN$\gamma$", r"RenCa CTL$\rightarrow$TNF$\alpha$"])
    ax_d_top.invert_yaxis()
    ax_d_top.set_ylim(1.62, -0.75)
    ax_d_top.set_xlim(-0.5, 13.8)
    ax_d_top.set_xticks([0, 5, 10])
    ax_d_top.set_xlabel("Top-100 within-model reversals (genes)")
    ax_d_top.legend(
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncol=2,
        columnspacing=0.9,
        handletextpad=0.3,
        borderaxespad=0.0,
    )
    clean_axes(ax_d_top, grid_axis="x")

    # Bottom sub-panel: Natural 0..155 gene scale holding 6-ctx bidirectional flips (135->112)
    # and two-step Core Top-100 complete 6-ctx coverage (77 -> 84 -> 98)!
    # Row 0: 6-ctx flips 135 -> 112 (showing A1=22 + A2=90 bar decomposition)
    ax_d_bot.barh(0, 22, left=0, height=0.52, color=PAL["risk"], alpha=0.88, edgecolor="white", lw=0.3, zorder=2)
    ax_d_bot.barh(0, 90, left=22, height=0.52, color=lighten(PAL["risk"], 0.48), edgecolor="white", lw=0.3, zorder=2)
    ax_d_bot.scatter([135], [0], s=22, facecolor="white", edgecolor=INK, linewidths=0.85, zorder=4)
    ax_d_bot.plot([112, 135], [0, 0], color=PAL["risk"], lw=1.1, zorder=3)
    ax_d_bot.text(11, 0, "A1:22", va="center", ha="center", fontsize=5.3, color="white", fontweight="bold", zorder=5)
    ax_d_bot.text(67, 0, "A2: 90", va="center", ha="center", fontsize=5.7, color=INK, zorder=5)
    ax_d_bot.text(138.0, 0, "135→112", va="center", ha="left", fontsize=spec.tick, color=PAL["risk"])

    # Row 1: Core Top-100 complete 6-ctx coverage 77 -> 84 (+7 orthology) -> 98 (+14 ranking)
    ax_d_bot.barh(1, 77, left=0, height=0.52, color="#CBD5E1", edgecolor="white", lw=0.3, zorder=2)
    ax_d_bot.barh(1, 7, left=77, height=0.52, color=lighten(PAL["core"], 0.35), edgecolor="white", lw=0.3, zorder=2)
    ax_d_bot.barh(1, 14, left=84, height=0.52, color=PAL["core"], edgecolor="white", lw=0.3, zorder=2)
    ax_d_bot.axvline(100, color=LINE_GREY, ls=":", lw=0.65, zorder=1)
    ax_d_bot.text(38.5, 1, "Legacy: 77", va="center", ha="center", fontsize=5.7, color=INK, zorder=5)
    ax_d_bot.text(101.5, 1, "77→84→98", va="center", ha="left", fontsize=spec.tick, color=PAL["core"], fontweight="bold")

    ax_d_bot.set_yticks([0, 1])
    ax_d_bot.set_yticklabels(["6-ctx flips", "Top-100 6-ctx"])
    ax_d_bot.invert_yaxis()
    ax_d_bot.set_ylim(1.62, -0.65)
    ax_d_bot.set_xlim(0, 178)
    ax_d_bot.set_xticks([0, 50, 100, 150])
    ax_d_bot.set_xlabel("Candidate genes (count)")
    clean_axes(ax_d_bot, grid_axis="x")

    # Shared bottom legend for Panels a & b
    hs_a, ls_a = ax_a.get_legend_handles_labels()
    hs_at, ls_at = ax_a_tot.get_legend_handles_labels()
    hs_b, ls_b = ax_b.get_legend_handles_labels()
    shared_legend(
        fig,
        handles=hs_a + hs_at + hs_b,
        labels=ls_a + ls_at + ls_b,
        ax=ax_leg,
        ncol=4,
        columnspacing=1.1,
        handletextpad=0.35,
    )

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a_tot, ax_b, ax_c, ax_d_top])
    export_v5("Fig2", fig, spec)


if __name__ == "__main__":
    make_fig2()
