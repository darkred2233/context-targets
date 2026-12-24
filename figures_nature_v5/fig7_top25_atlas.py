"""Figure 7 (180 x 168 mm, 1:1 double-column — Manuscript §2.6):
Clean-baseline `Core` Top-25 multi-context ComplexHeatmap/OncoPrint atlas,
arm-resolved single-gene profiles (RNF31, PTPN2, STK11), and genome-wide two-track
triage landscape.

Panels:
  a (Hero): Five-block coupled ComplexHeatmap + OncoPrint strictly ordered 01..25:
    (1) Functional module strip (TNF/LUBAC/NF-kB [9], Macroautophagy [10],
        IFN-JAK-STAT [2], Other [4]) + rank/gene + Core (-Z) bar,
    (2) Clean 25x6 diverging robust-Z heatmap (TwoSlopeNorm(-12, 0, +6), micro-dots
        marking |Z| >= 2.5 without 150-number clutter),
    (3) Quantitative external replication strip (P0 bar + exact hits/obs fraction +
        Cheruiyot IFN-gamma / TNF-alpha 8-model markers),
    (4) 6-column OncoPrint discrete annotation matrix (MaxZ, T-harm, T-dual+,
        OncoKB TSG, Expr <10%, IUIS IEI) + color-coded triage pathway pills.
  b-d: Shared-y single-gene evidence profiles for #1 RNF31, #3 PTPN2, and #64 STK11,
    with bars strictly sign-colored (blue = sensitization, brick-red = resistance)
    and overlaid with all 37 individual baseline experimental arm observations!
  e: Genome-wide 16,432-gene two-track triage landscape (Core -Z vs Worst-Context Max-Z)
    showing RRA's 7 high-Max-Z risk contaminants, #1 RNF31 / #3 PTPN2, and #64 STK11
    (+1.89) caught below +2.5 by the complementary OncoKB TSG guardrail.
"""

from __future__ import annotations

from matplotlib.colors import TwoSlopeNorm
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from theme_v5 import (
    CACHE_DIR,
    FAINT_GREY,
    FILL_GREY,
    INK,
    LINE_GREY,
    PAL,
    RISK_TINT,
    TEXT_SOFT,
    TOP25_MODULES,
    T_CHER,
    T_CLEAN,
    VAL_TINT,
    balanced_diverging_cmap,
    clean_axes,
    export_v5,
    gene_module_info,
    label_panels,
    lighten,
    new_figure,
    reference_line,
    shared_legend,
)


def make_fig7():
    fig, spec = new_figure("double", height_mm=168, preset="journal", constrained=True)
    outer = fig.add_gridspec(3, 1, height_ratios=[2.50, 0.96, 0.13])

    # Top coupled 4-axes ComplexHeatmap + OncoPrint (`a`)
    gs_top = outer[0].subgridspec(1, 4, width_ratios=[0.30, 1.04, 0.56, 0.98], wspace=0.025)
    ax_mod = fig.add_subplot(gs_top[0, 0])
    ax_hm = fig.add_subplot(gs_top[0, 1], sharey=ax_mod)
    ax_rep = fig.add_subplot(gs_top[0, 2], sharey=ax_mod)
    ax_grd = fig.add_subplot(gs_top[0, 3], sharey=ax_mod)

    # Bottom row: 3 shared-y single-gene arm-resolved profiles (`b-d`) + genome-wide landscape (`e`)
    gs_bot = outer[1].subgridspec(1, 4, width_ratios=[0.92, 0.88, 0.88, 1.18], wspace=0.10)
    ax_b = fig.add_subplot(gs_bot[0, 0])
    ax_c = fig.add_subplot(gs_bot[0, 1], sharey=ax_b)
    ax_d = fig.add_subplot(gs_bot[0, 2], sharey=ax_b)
    ax_e = fig.add_subplot(gs_bot[0, 3])

    ax_leg = fig.add_subplot(outer[2])

    top = pd.read_csv(T_CLEAN / "top25_clean_parental_triage.csv")
    disc = pd.read_csv(T_CLEAN / "discover_clean_parental.csv", index_col="gene")
    rep = pd.read_csv(T_CHER / "cheruiyot_top25_replication.csv")
    clust = pd.read_csv(T_CLEAN / "risk_recall_by_pathway_cluster.csv")
    arms_meta = pd.read_csv(T_CLEAN / "parental_arms.csv")
    arm_z_df = pd.read_csv(CACHE_DIR / "focal_genes_37arms_z.csv", index_col=0)

    c_ifn = rep[(rep.method == "Core") & (rep.context == "Cytokine_IFNg")].set_index("gene")
    c_tnf = rep[(rep.method == "Core") & (rep.context == "Cytokine_TNFa")].set_index("gene")

    cols = [
        "CAR-T_Coculture",
        "CTL_Coculture",
        "Cytokine_IFNg",
        "Cytokine_TNFa",
        "NK_Coculture",
        "InVivo_WT_Immune",
    ]
    ctx_short = ["CAR-T", "CTL", r"IFN$\gamma$", r"TNF$\alpha$", "NK", "In vivo"]
    arms37 = arms_meta[arms_meta.context.isin(cols)].copy()

    y25 = np.arange(25)

    # ==================================================================
    # PANEL A — BLOCK 1: Pathway Module Strip + Rank/Gene + Core (-Z) Bar
    # ==================================================================
    core_scores = top["core_z"].to_numpy(dtype=float)
    mod_colors = [gene_module_info(g)[1] for g in top.gene]

    for i in range(25):
        if i % 2 == 1:
            ax_mod.axhspan(i - 0.5, i + 0.5, color=FILL_GREY, alpha=0.65, zorder=0, lw=0)
        # Left functional-assembly colour tile
        ax_mod.add_patch(
            mpatches.Rectangle((-1.8, i - 0.42), 1.3, 0.84, facecolor=mod_colors[i], edgecolor="white", lw=0.25, zorder=3, clip_on=False)
        )

    ax_mod.barh(y25, core_scores, height=0.56, color=PAL["core"], alpha=0.82, edgecolor="white", lw=0.25, zorder=2)
    for i, cv in enumerate(core_scores):
        ax_mod.text(cv + 0.18, i, f"{cv:.1f}", va="center", ha="left", fontsize=5.2, color=TEXT_SOFT)

    ax_mod.set_yticks(y25)
    ax_mod.set_yticklabels([f"{r.clean_core_rank:02d}  {r.gene}" for r in top.itertuples()])
    ax_mod.set_ylim(24.5, -0.5)
    ax_mod.set_xlim(-1.9, 10.6)
    ax_mod.set_xticks([0, 4, 8])
    ax_mod.xaxis.tick_top()
    ax_mod.set_xlabel("Core (−Z)", fontsize=spec.tick)
    ax_mod.xaxis.set_label_position("top")
    ax_mod.tick_params(axis="y", length=0, pad=2)
    ax_mod.tick_params(axis="x", length=2, width=0.5)
    ax_mod.spines["bottom"].set_visible(False)
    ax_mod.spines["right"].set_visible(False)
    ax_mod.spines["left"].set_visible(False)

    # ==================================================================
    # PANEL A — BLOCK 2: Clean 25 x 6 Context Robust-Z Heatmap
    # ==================================================================
    z_mat = disc.loc[top.gene, cols].to_numpy(dtype=float)
    cmap = balanced_diverging_cmap()
    norm = TwoSlopeNorm(vmin=-12.0, vcenter=0.0, vmax=6.0)
    im = ax_hm.imshow(z_mat, cmap=cmap, norm=norm, aspect="auto")

    # Crisp white cell gridlines + subtle micro-dot marking strong |Z| >= 2.5 (zero 150-number clutter!)
    for i in range(25):
        for j in range(6):
            ax_hm.add_patch(mpatches.Rectangle((j - 0.5, i - 0.5), 1.0, 1.0, fill=False, edgecolor="white", lw=0.45, zorder=3))
            v = z_mat[i, j]
            if np.isfinite(v) and abs(v) >= 2.5:
                rgba = cmap(norm(v))
                lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
                dot_c = "white" if lum < 0.52 else INK
                ax_hm.scatter([j], [i], s=4.2, color=dot_c, alpha=0.85, edgecolors="none", zorder=4)

    ax_hm.set_xticks(np.arange(6))
    ax_hm.set_xticklabels(ctx_short)
    ax_hm.xaxis.tick_top()
    ax_hm.tick_params(axis="x", length=0, pad=2.5)
    ax_hm.tick_params(axis="y", left=False, labelleft=False)
    clean_axes(ax_hm, grid_axis=None, box=True)

    cax = ax_hm.inset_axes([0.04, -0.052, 0.92, 0.018])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both", ticks=[-12, -8, -4, 0, 3, 6])
    cb.set_label(r"Context robust $Z$ (dot: $|Z| \geq 2.5$)", fontsize=5.8)
    cb.ax.tick_params(labelsize=5.7, length=1.8, width=0.5)

    # ==================================================================
    # PANEL A — BLOCK 3: Quantitative External Replication (P0 + Cheruiyot)
    # ==================================================================
    p0_pct = np.array([100.0 * r.p0_hits / max(r.p0_observed, 1) for r in top.itertuples()])
    ifn_pct = np.array([100.0 * float(c_ifn.loc[g, "n_sens"]) / 8.0 for g in top.gene])
    tnf_pct = np.array([100.0 * float(c_tnf.loc[g, "n_sens"]) / 8.0 for g in top.gene])

    for i, r in enumerate(top.itertuples()):
        if i % 2 == 1:
            ax_rep.axhspan(i - 0.5, i + 0.5, color=FILL_GREY, alpha=0.65, zorder=0, lw=0)
        ax_rep.text(104.5, i, f"{r.p0_hits}/{r.p0_observed}", va="center", ha="left", fontsize=5.0, color=TEXT_SOFT)

    ax_rep.barh(y25, p0_pct, height=0.56, color="#CCD9E4", edgecolor="none", zorder=1, label="External P0 hit % (hits/obs)")
    ax_rep.scatter(ifn_pct, y25 - 0.13, s=12, color=PAL["core"], marker="o", zorder=3, label=r"Cheruiyot IFN$\gamma$ % (/8)")
    ax_rep.scatter(tnf_pct, y25 + 0.13, s=13, color=PAL["model"], marker="^", zorder=4, label=r"Cheruiyot TNF$\alpha$ % (/8)")

    ax_rep.set_xlim(-5, 134)
    ax_rep.set_xticks([0, 50, 100])
    ax_rep.xaxis.tick_top()
    ax_rep.set_xlabel("Ext. hit (%)", fontsize=spec.tick)
    ax_rep.xaxis.set_label_position("top")
    ax_rep.tick_params(axis="y", left=False, labelleft=False)
    ax_rep.tick_params(axis="x", length=2, width=0.5)
    ax_rep.spines["bottom"].set_visible(False)
    ax_rep.spines["right"].set_visible(False)
    ax_rep.spines["top"].set_visible(True)
    ax_rep.grid(axis="x", ls="--", lw=0.35, alpha=0.35)

    # ==================================================================
    # PANEL A — BLOCK 4: 6-Column OncoPrint Matrix + Triage Pathway Pills
    # ==================================================================
    ax_grd.set_xlim(0, 11.8)
    ax_grd.axis("off")

    g_hdrs = [
        (0.55, "MaxZ"),
        (1.55, "T-harm"),
        (2.55, "T-dual+"),
        (3.50, "TSG"),
        (4.45, "Expr<10"),
        (5.40, "IUIS"),
        (6.25, "Triage pathway"),
    ]
    for xh, htxt in g_hdrs:
        ax_grd.text(xh - (0.0 if xh > 6.0 else 0.14), -0.82, htxt, ha="left", va="bottom",
                    fontsize=5.4, color=INK, rotation=0 if xh > 6.0 else 38)

    path_map = {
        "A_research": ("Path A: In vivo window", PAL["global"]),
        "C_delivery_review": ("Path C: Delivery review", PAL["model"]),
        "TSG_hold": ("Path D: TSG hold", PAL["risk"]),
        "insufficient_or_gate": ("Gate: Expr / IUIS", PAL["study"]),
    }

    f_xs = [0.55, 1.55, 2.55, 3.50, 4.45, 5.40]
    f_cols = [PAL["risk"], PAL["model"], PAL["dual"], PAL["risk"], PAL["study"], PAL["study"]]
    f_mks = ["s", "s", "P", "s", "s", "s"]

    for i, r in enumerate(top.itertuples()):
        if i % 2 == 1:
            ax_grd.axhspan(i - 0.5, i + 0.5, color=FILL_GREY, alpha=0.65, zorder=0, lw=0)
        g = r.gene
        flags = [
            bool(disc.loc[g, "alert"]),
            bool(r.t_harm),
            bool(r.tcell_dual_benefit),
            bool(r.TSG),
            not bool(disc.loc[g, "expressed"]),
            bool(r.iuis_iei),
        ]
        for fx, fl, fc, fmk in zip(f_xs, flags, f_cols, f_mks):
            if fl:
                ax_grd.scatter([fx], [i], s=21 if fmk == "s" else 26, color=fc, marker=fmk, zorder=3)
            else:
                ax_grd.scatter([fx], [i], s=6, color="#D8DEE4", marker="o", zorder=2)

        ptxt, pcol = path_map[r.path_code]
        ax_grd.add_patch(
            mpatches.FancyBboxPatch((6.18, i - 0.36), 5.45, 0.72, boxstyle="round,pad=0.05,rounding_size=0.22",
                                    facecolor=lighten(pcol, 0.87), edgecolor=lighten(pcol, 0.35), lw=0.45, zorder=2)
        )
        ax_grd.text(6.35, i, ptxt, ha="left", va="center", fontsize=5.35, fontweight="bold", color=pcol, zorder=3)

    # ==================================================================
    # PANELS B-D: Sign-Coloured Archetype Profiles + 37-Arm Raw Observations!
    # ==================================================================
    archetypes = [
        (ax_b, "RNF31", "RNF31 (#1; Expr 9.5% + IUIS)"),
        (ax_c, "PTPN2", "PTPN2 (#3; OncoKB TSG)"),
        (ax_d, "STK11", "STK11 (#64; in vivo +1.89)"),
    ]
    x6 = np.arange(6)
    rng = np.random.default_rng(2026)

    for idx_p, (ax_p, g_sym, g_hdr) in enumerate(archetypes):
        vals = disc.loc[g_sym, cols].to_numpy(dtype=float)
        # Strictly sign-coloured bars: blue = sensitization (<0), brick-red = resistance (>0)!
        b_cols = [PAL["risk"] if v > 0 else PAL["core"] for v in vals]
        ax_p.bar(x6, vals, width=0.58, color=b_cols, alpha=0.84, edgecolor="white", lw=0.3, zorder=2)

        # Overlay real 37-arm single-experiment observations from `focal_genes_37arms_z.csv`!
        if g_sym in arm_z_df.index:
            g_arm_ser = arm_z_df.loc[g_sym]
            for j_ctx, ctx_key in enumerate(cols):
                keys_c = arms37.loc[arms37.context == ctx_key, "key"]
                arm_pts = g_arm_ser.reindex(keys_c).dropna().to_numpy(dtype=float)
                if arm_pts.size:
                    jit = rng.uniform(-0.15, 0.15, size=arm_pts.size)
                    ax_p.scatter(
                        np.full(arm_pts.size, j_ctx) + jit,
                        arm_pts,
                        s=8,
                        facecolor="white",
                        edgecolor=INK,
                        linewidths=0.55,
                        alpha=0.82,
                        zorder=4,
                        label="37-arm single screens" if (idx_p == 0 and j_ctx == 1) else "_nolegend_",
                    )

        reference_line(ax_p, "zero", color=INK, lw=0.6, ls="-")
        reference_line(ax_p, "hline", value=2.5, color=PAL["risk"], lw=0.65, ls="--")
        reference_line(ax_p, "hline", value=-2.5, color=PAL["global"], lw=0.6, ls="--")
        ax_p.text(0.03, 0.96, g_hdr, transform=ax_p.transAxes, ha="left", va="top",
                  fontsize=5.6, fontweight="bold", color=PAL["risk"] if g_sym == "STK11" else INK)

        ax_p.set_xticks(x6)
        ax_p.set_xticklabels(ctx_short, rotation=30, ha="right")
        ax_p.set_ylim(-16.5, 6.8)
        if idx_p == 0:
            ax_p.set_ylabel("Context / arm robust Z")
        else:
            ax_p.tick_params(labelleft=False)
        clean_axes(ax_p, grid_axis="y")

    # ==================================================================
    # PANEL E: Genome-Wide 16,432-Gene Two-Track Triage Landscape (Core vs Max-Z)
    # ==================================================================
    x_core = disc["core"].to_numpy(dtype=float)
    y_maxz = disc["Worst_Context_Z"].to_numpy(dtype=float)
    ok = np.isfinite(x_core) & np.isfinite(y_maxz)

    # Shaded safe Top-100 discovery zone (Core >= Top-100 cutoff & Max-Z < 2.5)
    c100_cut = float(disc.loc[disc["Core"] == 100, "core"].iloc[0])
    ax_e.add_patch(mpatches.Rectangle((c100_cut, -6.5), 8.6 - c100_cut, 2.5 - (-6.5),
                                      facecolor=VAL_TINT, alpha=0.70, edgecolor="none", zorder=0))
    ax_e.axhspan(2.5, 16.2, color=RISK_TINT, alpha=0.45, zorder=0, lw=0)

    ax_e.scatter(x_core[ok], y_maxz[ok], s=3.5, color="#B0BAC5", alpha=0.25, edgecolors="none", rasterized=True, zorder=1)
    reference_line(ax_e, "hline", value=2.5, color=PAL["risk"], lw=0.75, ls="--")
    reference_line(ax_e, "vline", value=c100_cut, color=PAL["core"], lw=0.65, ls=":")

    # Plot 9 Max-Z-caught independent tumor risks vs STK11 (#64) vs Top-25 clean candidates
    risk10 = sorted([g for gs_str in clust["genes"] for g in gs_str.split("|")])
    rra_top100_risks = [g for g in risk10 if int(disc.loc[g, "RRA"]) <= 100]
    other_risks = [g for g in risk10 if g not in rra_top100_risks and g != "STK11"]

    ax_e.scatter(disc.loc[top.gene, "core"], disc.loc[top.gene, "Worst_Context_Z"],
                 s=14, color=PAL["core"], edgecolors="white", linewidths=0.25, zorder=4, label="Core Top-25 (0/25 Max-Z)")
    ax_e.scatter(disc.loc[rra_top100_risks, "core"], disc.loc[rra_top100_risks, "Worst_Context_Z"],
                 s=20, marker="D", color=PAL["risk"], edgecolors="white", linewidths=0.3, zorder=5, label="RRA Top-100 risks (7)")
    if other_risks:
        ax_e.scatter(disc.loc[other_risks, "core"], disc.loc[other_risks, "Worst_Context_Z"],
                     s=16, marker="D", facecolor="white", edgecolor=PAL["risk"], linewidths=0.8, zorder=4)

    # Highlight #1 RNF31, #3 PTPN2, #64 STK11, and B2M/JAK1 in open label zones with clean thin leaders
    focal_e = [
        ("RNF31", (6.5, -4.9), PAL["core"]),
        ("PTPN2", (6.6, 1.3),  PAL["core"]),
        ("STK11", (5.1, 4.7),  PAL["model"]),
        ("JAK1",  (-0.5, 14.3), PAL["risk"]),
        ("B2M",   (0.2, 10.6),  PAL["risk"]),
    ]
    for g_sym, (tx_e, ty_e), col_e in focal_e:
        gx, gy = float(disc.loc[g_sym, "core"]), float(disc.loc[g_sym, "Worst_Context_Z"])
        if g_sym == "STK11":
            ax_e.scatter([gx], [gy], s=30, marker="o", facecolor=PAL["model"], edgecolor=INK, linewidths=0.85, zorder=6)
        ax_e.annotate(
            "STK11 (#64, TSG)" if g_sym == "STK11" else g_sym,
            xy=(gx, gy),
            xytext=(tx_e, ty_e),
            fontsize=5.4,
            fontweight="bold" if g_sym in {"STK11", "RNF31"} else "normal",
            color=col_e,
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="-", lw=0.4, color=col_e, shrinkA=1, shrinkB=2),
            zorder=7,
        )

    ax_e.set_xlim(-5.2, 8.5)
    ax_e.set_ylim(-5.8, 16.2)
    ax_e.set_xlabel("Track 1 Core score (−Z)")
    ax_e.set_ylabel("Track 2 Max-Z")
    clean_axes(ax_e, grid_axis="both")

    # Shared bottom legend: Functional module swatches + Replication & Landscape marks
    mod_handles = [
        mpatches.Patch(facecolor=cfg["color"], edgecolor="none", label=f"{m_name} ({len(cfg['genes'])})")
        for m_name, cfg in TOP25_MODULES.items()
    ]
    hs_rep, ls_rep = ax_rep.get_legend_handles_labels()
    hs_b, ls_b = ax_b.get_legend_handles_labels()
    hs_e, ls_e = ax_e.get_legend_handles_labels()
    h_dual = ax_grd.scatter([], [], s=22, marker="P", color=PAL["dual"], label="T-cell dual-benefit (10)")

    shared_legend(
        fig,
        handles=mod_handles + hs_rep + [h_dual] + hs_b + hs_e,
        labels=[h.get_label() for h in mod_handles] + ls_rep + ["T-cell dual-benefit (10)"] + ls_b + ls_e,
        ax=ax_leg,
        ncol=5,
        columnspacing=0.85,
        handletextpad=0.3,
    )

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.07, w_pad=0.03, rect=(0.0, 0.0, 1.0, 0.96))
    label_panels(fig, [ax_mod, ax_b, ax_c, ax_d, ax_e])
    export_v5("Fig7", fig, spec)


if __name__ == "__main__":
    make_fig7()
