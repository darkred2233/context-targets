"""Figure 1 (180 x 120 mm, 1:1 double-column Nature Methods / Nature Genetics schematic):
Context-Targets benchmark curation, two-track decoupled prioritization framework,
and four orthogonal validation & provenance-audit regimes.

Produces editable vector `pdf/Fig1.pdf`, `svg/Fig1.svg`, and `png/Fig1.png` (600 dpi)
directly matching the editable `.drawio` and `.pptx` sources in `drawio/`.
"""

from __future__ import annotations

import matplotlib.patches as mpatches

from theme_v5 import (
    FAINT_GREY,
    INK,
    LINE_GREY,
    PAL,
    RISK_TINT,
    TEXT_SOFT,
    VAL_TINT,
    export_v5,
    lighten,
    new_figure,
)


def _rbox(ax, x: float, y: float, w: float, h: float, fc="white", ec="#4D5E6E",
          lw: float = 0.7, ls: str = "-", pad: float = 0.35, rad: float = 1.2, zorder: int = 2):
    patch = mpatches.FancyBboxPatch(
        (x + pad, y + pad),
        w - 2 * pad,
        h - 2 * pad,
        boxstyle=f"round,pad={pad},rounding_size={rad}",
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
        linestyle=ls,
        zorder=zorder,
    )
    ax.add_patch(patch)
    return patch


def _arrow(ax, x0: float, y0: float, x1: float, y1: float, col="#4D5E6E",
           lw: float = 0.85, ls: str = "-", ms: float = 7.0, zorder: int = 4):
    arr = mpatches.FancyArrowPatch(
        (x0, y0),
        (x1, y1),
        connectionstyle="arc3,rad=0.0",
        arrowstyle="-|>,head_length=0.35,head_width=0.21",
        mutation_scale=ms,
        color=col,
        linewidth=lw,
        linestyle=ls,
        zorder=zorder,
    )
    ax.add_patch(arr)
    return arr


def _ortho_arrow(ax, pts: list[tuple[float, float]], col="#4D5E6E", lw: float = 0.85,
                 ls: str = "-", ms: float = 7.0, zorder: int = 4):
    for (xa, ya), (xb, yb) in zip(pts[:-2], pts[1:-1]):
        ax.plot([xa, xb], [ya, yb], color=col, lw=lw, ls=ls, solid_capstyle="round", zorder=zorder)
    if len(pts) >= 3:
        ax.plot([pts[-3][0], pts[-2][0]], [pts[-3][1], pts[-2][1]], color=col, lw=lw, ls=ls, solid_capstyle="round", zorder=zorder)
    _arrow(ax, pts[-2][0], pts[-2][1], pts[-1][0], pts[-1][1], col=col, lw=lw, ls=ls, ms=ms, zorder=zorder)


def make_fig1():
    fig, spec = new_figure("double", height_mm=120, preset="journal", constrained=False)
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    # Exact 1:1 physical millimetre coordinates: x in [0, 180], y in [0, 120] (top-down)
    ax.set_xlim(0.0, 180.0)
    ax.set_ylim(120.0, 0.0)
    ax.axis("off")

    fs_let = spec.letter   # 8.5 pt bold
    fs_b = spec.body       # 7.0 pt
    fs_t = spec.tick       # 6.5 pt

    # ==================================================================
    # MODULE CONTAINERS & ALIGNED PANEL LETTERS (a, b, c, d)
    # ==================================================================
    # Module a: Left column (x = 2.2..62.6, y = 5.6..77.2)
    _rbox(ax, 2.2, 5.6, 60.4, 71.6, fc="#F8FAFC", ec="#D2DCE6", lw=0.7, pad=0.35, rad=1.6, zorder=1)
    ax.text(2.2, 4.4, "a", fontsize=fs_let, fontweight="bold", ha="left", va="bottom", color=INK)
    ax.text(5.8, 4.5, "Archive curation & baseline de-confounding", fontsize=fs_b, fontweight="bold", ha="left", va="bottom", color=INK)

    # Module b: Top-right Track 1 (x = 66.8..177.8, y = 5.6..39.0)
    _rbox(ax, 66.8, 5.6, 111.0, 33.4, fc="#EEF5FB", ec="#9BC2E0", lw=0.75, pad=0.35, rad=1.6, zorder=1)
    ax.text(66.8, 4.4, "b", fontsize=fs_let, fontweight="bold", ha="left", va="bottom", color=INK)
    ax.text(70.4, 4.5, "Track 1: Coverage-attenuated & study-shrunk tumor sensitization ranking", fontsize=fs_b, fontweight="bold", ha="left", va="bottom", color=PAL["core"])

    # Module c: Mid-right Track 2 (x = 66.8..177.8, y = 43.8..77.2)
    # Title kept left of x=156 so the vertical coupling arrow at x=162.8 passes through open whitespace
    _rbox(ax, 66.8, 43.8, 111.0, 33.4, fc="#FCF4F3", ec="#E0AEAC", lw=0.75, pad=0.35, rad=1.6, zorder=1)
    ax.text(66.8, 42.6, "c", fontsize=fs_let, fontweight="bold", ha="left", va="bottom", color=INK)
    ax.text(70.4, 42.7, "Track 2: Orthogonal multi-guardrail risk triage (rank-order preserved)", fontsize=fs_b, fontweight="bold", ha="left", va="bottom", color=PAL["risk"])

    # Module d: Bottom full-width 4 validation regimes (x = 2.2..177.8, y = 83.4..118.0)
    _rbox(ax, 2.2, 83.4, 175.6, 34.6, fc="#F8FAFC", ec="#D2DCE6", lw=0.7, pad=0.35, rad=1.6, zorder=1)
    ax.text(2.2, 82.1, "d", fontsize=fs_let, fontweight="bold", ha="left", va="bottom", color=INK)
    ax.text(5.8, 82.2, "Four orthogonal validation & provenance-audit regimes", fontsize=fs_b, fontweight="bold", ha="left", va="bottom", color=INK)

    # ==================================================================
    # PANEL A: 136 -> 63 (+11 T-cell) -> 57 -> 45 -> 37 ARMS -> 16,432 MATRIX
    # ==================================================================
    # Step 1: 136 QC screens split
    _rbox(ax, 4.0, 7.8, 34.2, 11.8, fc="white", ec=LINE_GREY, lw=0.7)
    ax.text(5.6, 11.2, "136 QC CRISPR screens", fontsize=fs_t, fontweight="bold", color=INK, va="center")
    ax.text(5.6, 15.8, "63 tumor core (18 studies)", fontsize=5.9, color=TEXT_SOFT, va="center")

    _rbox(ax, 40.4, 7.8, 20.4, 11.8, fc=VAL_TINT, ec=PAL["global"], lw=0.7, ls="--")
    ax.text(50.6, 11.2, "11 primary T-cell", fontsize=5.9, fontweight="bold", color=PAL["global"], ha="center", va="center")
    ax.text(50.6, 15.8, "Track 2 only", fontsize=5.7, color=TEXT_SOFT, ha="center", va="center")
    _arrow(ax, 38.2, 13.7, 40.5, 13.7, col=PAL["global"], lw=0.75, ls="--", ms=5.8)

    # Step 2: 57 baseline screens -> 45 arms (clean horizontal exclusion branch, zero diagonal crossing)
    _arrow(ax, 21.1, 19.6, 21.1, 23.0, col=INK, lw=0.8)
    _rbox(ax, 4.0, 22.9, 34.2, 13.2, fc="white", ec=LINE_GREY, lw=0.7)
    ax.text(5.6, 26.5, "57 baseline LOF screens", fontsize=fs_t, fontweight="bold", color=INK, va="center")
    ax.text(5.6, 31.6, "Merged → 45 arms (16 studies)", fontsize=5.8, color=TEXT_SOFT, va="center")

    _rbox(ax, 40.4, 22.9, 20.4, 13.2, fc=RISK_TINT, ec=PAL["risk"], lw=0.65, ls="--")
    ax.text(50.6, 26.0, "−6 non-baseline", fontsize=5.8, fontweight="bold", color=PAL["risk"], ha="center", va="center")
    ax.text(50.6, 29.8, "4 Fitm2/Atg12-KO", fontsize=5.4, color=TEXT_SOFT, ha="center", va="center")
    ax.text(50.6, 33.3, "Ifngr1-KO · CRISPRa", fontsize=5.2, color=TEXT_SOFT, ha="center", va="center")
    _arrow(ax, 38.2, 29.5, 40.5, 29.5, col=PAL["risk"], lw=0.7, ls="--", ms=5.6)

    # Step 3: 37 non-redundant primary arms + shared-NSG topology glyph
    _arrow(ax, 21.1, 36.1, 21.1, 39.5, col=INK, lw=0.8)
    _rbox(ax, 4.0, 39.4, 34.2, 15.6, fc="white", ec=PAL["core"], lw=1.0)
    ax.text(5.6, 43.0, "37 primary baseline arms", fontsize=fs_t, fontweight="bold", color=PAL["core"], va="center")
    ax.text(5.6, 47.4, "16 studies · 6 contexts", fontsize=5.9, color=INK, va="center")
    ax.text(5.6, 51.8, "(+16 cytokine → 53a set)", fontsize=5.7, color=PAL["study"], va="center")

    _rbox(ax, 40.4, 39.4, 20.4, 15.6, fc=RISK_TINT, ec=PAL["risk"], lw=0.65, ls="--")
    ax.text(50.6, 42.3, "−8 shared-NSG", fontsize=5.8, fontweight="bold", color=PAL["risk"], ha="center", va="center")
    # Mini denominator-coupling topology glyph: NSG -> WT (kept) & NSG -> ICB (excluded)
    ax.add_patch(mpatches.Circle((44.4, 48.8), 1.4, fc="white", ec=INK, lw=0.55, zorder=3))
    ax.text(44.4, 48.8, "N", fontsize=5.1, ha="center", va="center", color=INK, zorder=4)
    ax.add_patch(mpatches.Circle((52.2, 46.4), 1.3, fc="#D5E8F2", ec=PAL["core"], lw=0.55, zorder=3))
    ax.add_patch(mpatches.Circle((52.2, 51.4), 1.3, fc="#FAD0CC", ec=PAL["risk"], lw=0.55, zorder=3))
    ax.plot([45.8, 50.8], [48.3, 46.6], color=PAL["core"], lw=0.6, zorder=3)
    ax.plot([45.8, 50.8], [49.3, 51.2], color=PAL["risk"], lw=0.6, ls=":", zorder=3)
    ax.text(56.6, 46.4, "WT", fontsize=5.4, color=INK, ha="center", va="center")
    ax.text(56.6, 51.4, "ICB×", fontsize=5.4, color=PAL["risk"], fontweight="bold", ha="center", va="center")
    _arrow(ax, 38.2, 47.2, 40.5, 47.2, col=PAL["risk"], lw=0.7, ls="--", ms=5.6)

    # Step 4: Harmonization + DepMap de-confounding + 16,432 x 6 Z-matrix glyph
    _arrow(ax, 21.1, 55.0, 21.1, 58.4, col=PAL["core"], lw=0.9)
    _rbox(ax, 4.0, 58.3, 56.8, 16.8, fc=VAL_TINT, ec=PAL["global"], lw=0.95)
    ax.text(5.6, 62.0, "Orthology & 2D de-confounding", fontsize=fs_t, fontweight="bold", color="#074F47", va="center")
    ax.text(5.6, 66.5, "MGI–HGNC 1:1 + alias collapse", fontsize=5.8, color=INK, va="center")
    ax.text(5.6, 70.9, "DepMap 2D residual · 16,432 genes", fontsize=5.8, color=TEXT_SOFT, va="center")

    # Composite 5x6 miniature Z-matrix tile glyph on right side of Step 4 box
    mat_colors = [
        ["#015696", "#0B75B3", "#4596CD", "#012A61", "#89CAEA", "#4596CD"],
        ["#4596CD", "#015696", "#0B75B3", "#F4F2F0", "#4596CD", "#89CAEA"],
        ["#89CAEA", "#0B75B3", "#F4F2F0", "#015696", "#89CAEA", "#BBE6FA"],
        ["#BBE6FA", "#C84747", "#982B2D", "#F4F2F0", "#0B75B3", "#DE6A69"],
        ["#F4F2F0", "#89CAEA", "#BBE6FA", "#DCE2E8", "#F4F2F0", "#89CAEA"],
    ]
    gx0, gy0, cw, ch = 45.2, 60.4, 2.25, 2.2
    for r_i in range(5):
        for c_j in range(6):
            ax.add_patch(
                mpatches.Rectangle(
                    (gx0 + c_j * cw, gy0 + r_i * ch),
                    cw - 0.25,
                    ch - 0.25,
                    facecolor=mat_colors[r_i][c_j],
                    edgecolor="white",
                    linewidth=0.25,
                    zorder=3,
                )
            )
    ax.text(gx0 + 6.9, gy0 + 12.4, "16,432 × 6 Z", fontsize=5.4, color="#074F47", ha="center", va="center")

    # ==================================================================
    # PARALLEL BIFURCATION CORRIDOR (x = 64.2 / 65.4) FROM ALL 16,432 GENES
    # ==================================================================
    _ortho_arrow(ax, [(60.8, 65.6), (64.1, 65.6), (64.1, 22.3), (68.7, 22.3)], col=PAL["core"], lw=1.05)
    _ortho_arrow(ax, [(60.8, 68.0), (64.1, 68.0), (64.1, 60.5), (68.7, 60.5)], col=PAL["risk"], lw=1.05)
    _ortho_arrow(ax, [(60.8, 13.7), (65.4, 13.7), (65.4, 53.5), (68.7, 53.5)], col=PAL["global"], lw=0.75, ls="--")

    # ==================================================================
    # PANEL B: TRACK 1 COVERAGE ATTENUATION & STUDY-SHRINKAGE AGGREGATION
    # ==================================================================
    # Block B1: Coverage attenuation
    _rbox(ax, 68.6, 8.8, 33.4, 27.6, fc="white", ec="#7DAED3", lw=0.75)
    ax.text(70.2, 12.5, "1. Coverage attenuation", fontsize=fs_t, fontweight="bold", color=PAL["core"], va="center")
    ax.text(70.2, 17.0, "Attenuate sparse contexts", fontsize=5.8, color=INK, va="center")
    ax.text(70.2, 21.0, "before MAD re-scaling:", fontsize=5.8, color=TEXT_SOFT, va="center")
    _rbox(ax, 70.0, 24.4, 30.6, 9.6, fc="#F3F8FC", ec="#C5DCEF", lw=0.5, pad=0.2, rad=0.8)
    ax.text(85.3, 29.2, r"$Z_{g,c} = \mathrm{rZ}\!\left(\bar{Z}_{g,c}\sqrt{n_{\mathrm{obs}}/S_c}\right)$",
            fontsize=6.2, color=INK, ha="center", va="center")

    # Block B2: Study-count shrinkage weights + proportional bar miniature
    _arrow(ax, 102.0, 22.3, 104.9, 22.3, col=PAL["core"], lw=0.9)
    _rbox(ax, 104.8, 8.8, 38.0, 27.6, fc="white", ec=PAL["core"], lw=0.95)
    ax.text(106.4, 12.5, "2. Study-shrinkage weights", fontsize=fs_t, fontweight="bold", color=PAL["core"], va="center")
    ax.text(106.4, 17.0, r"$w_c = S_c/(S_c+2)$  (TNF$\alpha$: 9.6%)", fontsize=5.9, color=INK, va="center")

    w_shares = [("CAR-T", 21.65), ("CTL", 20.62), ("NK", 19.24), (r"IFN$\gamma$", 14.43), ("Vivo", 14.43), (r"TNF$\alpha$", 9.62)]
    bx0, by_base = 107.2, 31.4
    ax.plot([bx0 - 0.6, bx0 + 33.4], [by_base, by_base], color=LINE_GREY, lw=0.55, zorder=3)
    for idx_w, (w_lab, w_pct) in enumerate(w_shares):
        bh = w_pct * 0.42
        b_col = PAL["core"] if idx_w < 5 else lighten(PAL["core"], 0.45)
        ax.add_patch(
            mpatches.Rectangle(
                (bx0 + idx_w * 5.5, by_base - bh),
                3.8,
                bh,
                facecolor=b_col,
                edgecolor="white",
                linewidth=0.25,
                zorder=3,
            )
        )
        ax.text(bx0 + idx_w * 5.5 + 1.9, by_base + 2.3, w_lab, fontsize=5.1, color=TEXT_SOFT, ha="center", va="center")

    # Block B3: Track 1 outputs (`Core` & `Global`)
    _arrow(ax, 142.8, 22.3, 145.7, 22.3, col=PAL["core"], lw=0.9)
    _rbox(ax, 145.6, 8.8, 30.2, 27.6, fc=VAL_TINT, ec=PAL["global"], lw=0.95)
    ax.text(147.2, 12.5, "3. Discovery ranks", fontsize=fs_t, fontweight="bold", color="#074F47", va="center")
    ax.text(160.7, 18.2, r"$\mathrm{Core}_g = -\frac{\sum_{c\in\mathcal{O}} w_c Z_{g,c}}{\sum_{c=1}^{6} w_c}$",
            fontsize=6.3, color=INK, ha="center", va="center")
    ax.text(147.2, 25.4, "• Core & Global lists", fontsize=5.8, color=INK, va="center")
    ax.text(147.2, 29.5, "• Top-25 enriched pool", fontsize=5.8, fontweight="bold", color=PAL["core"], va="center")
    ax.text(147.2, 33.6, "• 0–1 risk in Top-100", fontsize=5.7, color=TEXT_SOFT, va="center")

    # ==================================================================
    # PANEL C: TRACK 2 FIVE ORTHOGONAL GUARDRAILS & EQUAL-BUDGET TRIAGE
    # ==================================================================
    # Block C1: Wider guardrail box (w=46.0) so all 5 items sit comfortably inside
    _rbox(ax, 68.6, 47.0, 45.8, 27.8, fc="white", ec="#D18C8A", lw=0.8)
    ax.text(70.2, 50.6, "5 parallel guardrails (16,432 genes)", fontsize=fs_t, fontweight="bold", color=PAL["risk"], va="center")
    guard_items = [
        (PAL["risk"],  r"G1  Max-Z $\geq +2.5$ ($B = 681$, 4.14%)"),
        (PAL["model"], "G2  Primary T-cell harm / dual-benefit"),
        (PAL["risk"],  "G3  OncoKB TSG / dual-role genetics"),
        (PAL["study"], "G4  scRNA malignant ≥10% & 3D > −0.6"),
        (PAL["study"], "G5  IUIS 2024 human IEI genetics"),
    ]
    for idx_g, (g_col, g_txt) in enumerate(guard_items):
        gy = 55.2 + idx_g * 4.2
        ax.add_patch(mpatches.Rectangle((70.2, gy - 1.15), 1.7, 2.3, facecolor=g_col, edgecolor="none", zorder=3))
        ax.text(72.8, gy, g_txt, fontsize=5.65, color=INK, va="center")

    # Block C2: Genome-wide equal-budget benchmark (B = 681)
    _arrow(ax, 114.4, 60.9, 117.2, 60.9, col=PAL["risk"], lw=0.9)
    _rbox(ax, 117.1, 47.0, 26.8, 27.8, fc="white", ec=PAL["risk"], lw=0.85)
    ax.text(118.5, 50.6, "Equal-budget audit", fontsize=fs_t, fontweight="bold", color=PAL["risk"], va="center")
    ax.text(118.5, 55.2, "At B = 681 (4.14%):", fontsize=5.7, color=INK, va="center")
    ax.text(118.5, 59.5, "• 9/10 tumor risks", fontsize=5.8, fontweight="bold", color=PAL["core"], va="center")
    ax.text(118.5, 63.4, "  (5/6 clusters; 21.7×)", fontsize=5.5, color=TEXT_SOFT, va="center")
    ax.text(118.5, 67.6, "• 0/17 clinical flags", fontsize=5.8, fontweight="bold", color=PAL["global"], va="center")
    ax.text(118.5, 71.8, "• TSG catches STK11", fontsize=5.6, color=PAL["risk"], va="center")

    # Block C3: Coupled Two-Track Actionable Triage Routes (Top-25 -> 4 Paths)
    _arrow(ax, 143.9, 60.9, 146.7, 60.9, col=PAL["risk"], lw=0.9)
    # Clean vertical coupling arrow at x=162.8 (completely clear of Panel c header!)
    _arrow(ax, 162.8, 36.4, 162.8, 47.1, col=PAL["core"], lw=1.0)
    _rbox(ax, 146.6, 47.0, 29.2, 27.8, fc="white", ec=PAL["core"], lw=0.95)
    ax.text(148.0, 50.6, "Top-25 triage routes", fontsize=fs_t, fontweight="bold", color=INK, va="center")
    routes = [
        (PAL["global"], "Path A: In vivo window (15)"),
        (PAL["model"],  "Path C: Delivery review (5)"),
        (PAL["risk"],   "Path D: TSG hold (4)"),
        (PAL["study"],  "Gate: Expr / IUIS (1)"),
    ]
    for idx_r, (r_col, r_txt) in enumerate(routes):
        ry = 55.8 + idx_r * 4.8
        _rbox(ax, 147.8, ry - 1.95, 26.8, 3.9, fc=lighten(r_col, 0.87), ec=r_col, lw=0.55, pad=0.1, rad=0.7)
        ax.text(148.9, ry, r_txt, fontsize=5.55, fontweight="bold", color=r_col, va="center")

    # ==================================================================
    # PANEL D: FOUR ORTHOGONAL VALIDATION & PROVENANCE-AUDIT EXITS
    # Routing bus placed cleanly INSIDE top of Module d (y = 85.4), zero clash with header!
    # ==================================================================
    ax.plot([162.8, 162.8], [74.8, 85.4], color=LINE_GREY, lw=0.75, ls="--", zorder=2)
    ax.plot([23.5, 162.8], [85.4, 85.4], color=LINE_GREY, lw=0.75, ls="--", zorder=2)
    for vx_c in (23.5, 67.5, 111.5, 155.5):
        _arrow(ax, vx_c, 85.4, vx_c, 88.2, col=LINE_GREY, lw=0.75, ms=5.8)

    val_cards = [
        (
            4.0,
            "1. Strict internal LOSO",
            "16 studies · 36 testable arms",
            "Drops test study + same model;\nfold-wise weight recomputation",
            "Top 1–25 > 26–100 in 15/16 (Fig. 3)",
            PAL["core"],
            "loso_grid",
        ),
        (
            48.0,
            "2. External P0 benchmark",
            "5 independent studies · 10 arms",
            "Dual denominators (/K & /n_obs);\nsealed blind vs unblinded audit",
            "+23.5 pp excess hit rate (Figs. 3, 5)",
            PAL["global"],
            "bars",
        ),
        (
            92.0,
            "3. 8-model dual-cytokine",
            "16 baseline arms (→ 53a set)",
            "Reference-free sgRNA contrast Δ;\n1,000 balanced 2+2 split-halves",
            "13.2× IFNγ / 14.3× TNFα (Fig. 4)",
            PAL["model"],
            "quad",
        ),
        (
            136.0,
            "4. 2022 replay & risk audit",
            "15 pre-2023 studies · DepMap 22Q4",
            "Source-independent positives/risks;\nhypergeometric P(0) & |Z|<2.5 audit",
            "9/10 risks @ B=681; 0/17 clin. (Fig. 6)",
            PAL["study"],
            "time",
        ),
    ]

    for x_card, title_c, sub_c, body_c, res_c, col_c, glyph_kind in val_cards:
        _rbox(ax, x_card, 88.2, 39.6, 27.6, fc="white", ec=lighten(col_c, 0.35), lw=0.8)
        ax.add_patch(mpatches.Rectangle((x_card + 0.55, 88.75), 38.5, 1.25, facecolor=col_c, edgecolor="none", zorder=3))
        ax.text(x_card + 1.8, 92.4, title_c, fontsize=6.1, fontweight="bold", color=col_c, va="center")
        ax.text(x_card + 1.8, 96.4, sub_c, fontsize=5.65, fontweight="bold", color=INK, va="center")
        ax.text(x_card + 1.8, 102.3, body_c, fontsize=5.55, color=TEXT_SOFT, va="center", linespacing=1.24)
        ax.text(x_card + 1.8, 112.4, res_c, fontsize=5.5, fontweight="bold", color=INK, va="center")

        # Mini semantic glyph positioned cleanly in top-right corner (x_card + 33.0) clear of title & subtitle
        gx = x_card + 33.0
        gy = 90.8
        if glyph_kind == "loso_grid":
            gcols = [PAL["core"], PAL["risk"], PAL["model"], PAL["global"]]
            for gi in range(4):
                ax.add_patch(mpatches.Rectangle((gx + (gi % 2) * 2.4, gy + (gi // 2) * 2.3), 2.0, 1.9, fc=gcols[gi], ec="white", lw=0.25, zorder=4))
        elif glyph_kind == "bars":
            for gi, gh in enumerate([4.1, 2.6, 1.3]):
                ax.add_patch(mpatches.Rectangle((gx + gi * 1.7, gy + 4.3 - gh), 1.3, gh, fc=PAL["global"] if gi == 0 else FAINT_GREY, ec="none", zorder=4))
        elif glyph_kind == "quad":
            ax.add_patch(mpatches.Rectangle((gx, gy), 2.3, 2.1, fc="#D5E8F2", ec="white", lw=0.25, zorder=4))
            ax.add_patch(mpatches.Rectangle((gx + 2.3, gy), 2.3, 2.1, fc="#EFEFEF", ec="white", lw=0.25, zorder=4))
            ax.add_patch(mpatches.Rectangle((gx, gy + 2.1), 2.3, 2.1, fc="#C2E5D3", ec="white", lw=0.25, zorder=4))
            ax.add_patch(mpatches.Rectangle((gx + 2.3, gy + 2.1), 2.3, 2.1, fc="#F7DFD6", ec="white", lw=0.25, zorder=4))
        elif glyph_kind == "time":
            ax.plot([gx - 0.2, gx + 4.8], [gy + 2.1, gy + 2.1], color=PAL["study"], lw=0.75, zorder=4)
            ax.scatter([gx + 1.1, gx + 3.8], [gy + 2.1, gy + 2.1], s=8, color=[PAL["study"], PAL["model"]], zorder=5)

    export_v5("Fig1", fig, spec)


if __name__ == "__main__":
    make_fig1()
