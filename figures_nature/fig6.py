"""Figure 6 (180 x 156 mm, 1:1 double-column):
Clean-baseline `Core` top-25 multi-context atlas, coupled visual replication
profile, four-guardrail triage matrix, and three-archetype shared-y small multiples.

Composition:
  * Top (`a`): Three coupled blocks sharing exact 25-gene row order —
    (1) 25x6 diverging heatmap (`diverging_cmap()`, neutral pinned to 0.5,
        `TwoSlopeNorm(vcenter=0)`, slim colorbar with `extend='both'`),
    (2) quantitative external replication strip (`0-100%` axis: P0 bar +
        Cheruiyot IFN-gamma / TNF-alpha markers), and
    (3) four-guardrail matrix + triage pathway class.
  * Bottom (`b-d`, `composition.md` Template 7 — Small multiples):
    Three shared-y profile panels for #1 `RNF31`, #3 `PTPN2`, and #64 `STK11`.
"""

from __future__ import annotations
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

from nature_style import (
    new_figure,
    clean_axes,
    label_panels,
    shared_legend,
    reference_line,
    diverging_cmap,
)
from theme_ct import (
    CT,
    INK,
    TEXT_SOFT,
    FILL_GREY,
    T_CLEAN,
    T_CHER,
    export_1to1,
)


def make_fig6():
    fig, spec = new_figure("double", height_mm=162, preset="journal", constrained=True)
    outer = fig.add_gridspec(3, 1, height_ratios=[2.45, 0.85, 0.10])
    gs_top = outer[0].subgridspec(1, 3, width_ratios=[1.12, 0.42, 0.78], wspace=0.03)
    gs_bot = outer[1].subgridspec(1, 3, wspace=0.06)

    ax_hm = fig.add_subplot(gs_top[0, 0])
    ax_rep = fig.add_subplot(gs_top[0, 1], sharey=ax_hm)
    ax_grd = fig.add_subplot(gs_top[0, 2], sharey=ax_hm)

    ax_b = fig.add_subplot(gs_bot[0, 0])
    ax_c = fig.add_subplot(gs_bot[0, 1], sharey=ax_b)
    ax_d = fig.add_subplot(gs_bot[0, 2], sharey=ax_b)
    ax_leg = fig.add_subplot(outer[2])

    top = pd.read_csv(T_CLEAN / "top25_clean_parental_triage.csv")
    disc = pd.read_csv(T_CLEAN / "discover_clean_parental.csv", index_col="gene")
    rep = pd.read_csv(T_CHER / "cheruiyot_top25_replication.csv")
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
    z_mat = disc.loc[top.gene, cols].to_numpy(dtype=float)

    # ------------------------------------------------------------------
    # Panel a (Block 1): 25 x 6 robust-Z heatmap (`diverging_cmap`)
    # ------------------------------------------------------------------
    cmap = diverging_cmap()
    norm = TwoSlopeNorm(vmin=-15.0, vcenter=0.0, vmax=4.0)
    im = ax_hm.imshow(z_mat, cmap=cmap, norm=norm, aspect="auto")

    ctx_short = ["CAR-T", "CTL", r"IFN$\gamma$", r"TNF$\alpha$", "NK", "In vivo"]
    ax_hm.set_xticks(np.arange(6))
    ax_hm.set_xticklabels(ctx_short)
    ax_hm.xaxis.tick_top()
    ax_hm.set_yticks(np.arange(25))
    ax_hm.set_yticklabels([f"{r.clean_core_rank:02d} {r.gene}" for r in top.itertuples()])
    ax_hm.tick_params(length=0, pad=3)
    clean_axes(ax_hm, grid_axis=None, box=True)

    for i in range(25):
        for j in range(6):
            v = z_mat[i, j]
            if not np.isfinite(v):
                continue
            rgba = cmap(norm(v))
            lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
            ax_hm.text(
                j, i, f"{v:+.1f}",
                ha="center", va="center",
                fontsize=spec.tick,
                color="white" if lum < 0.46 else "#222222",
            )

    cax = ax_hm.inset_axes([0.04, -0.056, 0.92, 0.020])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both", ticks=[-15, -10, -5, 0, 2, 4])
    cb.set_label("Context robust Z-score (negative = sensitization)", fontsize=spec.tick)
    cb.ax.tick_params(labelsize=spec.tick, length=2, width=0.5)

    # ------------------------------------------------------------------
    # Panel a (Block 2): Coupled quantitative external replication strip (0-100%)
    # ------------------------------------------------------------------
    y25 = np.arange(25)
    p0_pct = np.array([100.0 * r.p0_hits / max(r.p0_observed, 1) for r in top.itertuples()])
    ifn_pct = np.array([100.0 * float(c_ifn.loc[g, "n_sens"]) / 8.0 for g in top.gene])
    tnf_pct = np.array([100.0 * float(c_tnf.loc[g, "n_sens"]) / 8.0 for g in top.gene])

    for i in range(25):
        if i % 2 == 1:
            ax_rep.axhspan(i - 0.5, i + 0.5, color=FILL_GREY, alpha=0.65, zorder=0, lw=0)
    ax_rep.barh(y25, p0_pct, height=0.52, color="#D3DEE6", edgecolor="none", zorder=1, label="External P0 hit %")
    ax_rep.scatter(ifn_pct, y25 - 0.12, s=13, color=CT["context"], marker="o", zorder=3, label=r"Cheruiyot IFN$\gamma$ % (/8)")
    ax_rep.scatter(tnf_pct, y25 + 0.12, s=14, color=CT["model"], marker="^", zorder=4, label=r"Cheruiyot TNF$\alpha$ % (/8)")

    ax_rep.set_xlim(-6, 108)
    ax_rep.set_xticks([0, 50, 100])
    ax_rep.xaxis.tick_top()
    ax_rep.set_xlabel("Ext. hit (%)", fontsize=spec.tick)
    ax_rep.xaxis.set_label_position("top")
    ax_rep.tick_params(axis="y", left=False, labelleft=False)
    ax_rep.spines["bottom"].set_visible(False)
    ax_rep.spines["right"].set_visible(False)
    ax_rep.spines["top"].set_visible(True)
    ax_rep.grid(axis="x", ls="--", lw=0.35, alpha=0.35)

    # ------------------------------------------------------------------
    # Panel a (Block 3): Coupled 4-guardrail matrix & triage pathway
    # ------------------------------------------------------------------
    ax_grd.set_xlim(0, 9.5)
    ax_grd.axis("off")

    g_hdrs = [
        (0.50, "MaxZ"),
        (1.60, "T-cell"),
        (2.65, "TSG"),
        (3.60, "Gate"),
        (4.45, "Triage pathway"),
    ]
    for xh, htxt in g_hdrs:
        ax_grd.text(xh, -0.95, htxt, ha="left" if xh > 4.1 else "center", va="bottom", fontsize=spec.tick, color=INK)

    path_map = {
        "A_research": ("Path A: In vivo window", CT["teal"]),
        "C_delivery_review": ("Path C: Targeted delivery", CT["model"]),
        "TSG_hold": ("Path D: TSG hold", CT["risk"]),
        "insufficient_or_gate": ("Expr / IUIS review", CT["study"]),
    }

    for i, r in enumerate(top.itertuples()):
        if i % 2 == 1:
            ax_grd.axhspan(i - 0.5, i + 0.5, color=FILL_GREY, alpha=0.65, zorder=0, lw=0)
        g = r.gene
        flags = [
            bool(disc.loc[g, "alert"]),
            bool(r.t_harm),
            bool(r.TSG),
            (not bool(disc.loc[g, "expressed"])) or bool(r.iuis_iei),
        ]
        f_xs = [0.50, 1.60, 2.65, 3.60]
        f_cs = [CT["risk"], CT["model"], CT["risk"], CT["study"]]
        for fx, fl, fc in zip(f_xs, flags, f_cs):
            if fl:
                ax_grd.scatter([fx], [i], s=22, color=fc, marker="s", zorder=3)
            else:
                ax_grd.scatter([fx], [i], s=8, color="#D8DEE3", marker="o", zorder=2)

        ptxt, pcol = path_map[r.path_code]
        ax_grd.text(4.45, i, ptxt, ha="left", va="center", fontsize=spec.tick, color=pcol)

    # ------------------------------------------------------------------
    # Panels b-d (`Template 7` Small multiples): 3 mechanistic archetypes
    # ------------------------------------------------------------------
    archetypes = [
        (ax_b, "RNF31", CT["study"], "RNF31 (#1; Expr 9.5% + IUIS)"),
        (ax_c, "PTPN2", CT["context"], "PTPN2 (#3; OncoKB TSG)"),
        (ax_d, "STK11", CT["risk"], "STK11 (#64; Max-Z +1.89, TSG caught)"),
    ]
    x6 = np.arange(6)
    for idx_p, (ax_p, g_sym, g_col, g_lbl) in enumerate(archetypes):
        vals = disc.loc[g_sym, cols].to_numpy(dtype=float)
        ax_p.bar(x6, vals, width=0.58, color=g_col, edgecolor="white", lw=0.3, zorder=3, label=g_lbl)
        reference_line(ax_p, "zero", color=INK, lw=0.6, ls="-")
        reference_line(ax_p, "hline", value=2.5, color=CT["risk"], lw=0.7)
        reference_line(ax_p, "hline", value=-2.5, color=CT["teal"], lw=0.65)
        if g_sym == "STK11":
            ax_p.text(5.0, 2.75, "+1.89", ha="center", va="bottom", fontsize=spec.tick, color=CT["risk"])
        ax_p.set_xticks(x6)
        ax_p.set_xticklabels(ctx_short, rotation=28, ha="right")
        ax_p.set_ylim(-16.5, 5.4)
        if idx_p == 0:
            ax_p.set_ylabel("Robust Z-score")
        else:
            ax_p.tick_params(labelleft=False)
        clean_axes(ax_p, grid_axis="y")

    # Shared bottom legend collecting Block 2 replication encodings + b-d archetypes
    hs_rep, ls_rep = ax_rep.get_legend_handles_labels()
    hs_arch = []
    ls_arch = []
    for ax_p, _, _, _ in archetypes:
        h_i, l_i = ax_p.get_legend_handles_labels()
        hs_arch.extend(h_i)
        ls_arch.extend(l_i)
    shared_legend(fig, handles=hs_rep + hs_arch, labels=ls_rep + ls_arch, ax=ax_leg, ncol=3)

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.09, w_pad=0.03, rect=(0.0, 0.0, 1.0, 0.96))
    label_panels(fig, [ax_hm, ax_b, ax_c, ax_d])
    export_1to1("Fig6", fig, spec)


if __name__ == "__main__":
    make_fig6()
