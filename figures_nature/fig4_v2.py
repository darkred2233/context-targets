"""Figure 4 v2 (180 x 106 mm, 1:1 double-column):
Internal-versus-external bidirectional-alarm reversal comparison and
subset-resolved 2022 temporal replay distributions.

Saved separately as `Fig4_v2.{pdf,svg,png}` alongside existing `Fig4.*`.
All counts, means, paired SEs, and subset highlights are computed directly
from the source CSV tables (`workflow.md` §7, `panels.md` §2-4).
"""

from __future__ import annotations
from matplotlib.patches import ConnectionPatch, Rectangle
import numpy as np
import pandas as pd

from nature_style import (
    new_figure,
    clean_axes,
    label_panels,
    shared_legend,
    reference_line,
)
from nature_panels import state_bands
from theme_ct import (
    CT,
    INK,
    TEXT_SOFT,
    LINE_GREY,
    FAINT_GREY,
    FILL_GREY,
    ROOT,
    T_CLEAN,
    T_HARD,
    export_1to1,
)

LOSO_AUTHOR_YEAR = {
    "ICRAFT_PMID32001516": "Singh 2020",
    "Lawson_PMID32968282": "Lawson 2020",
    "Feng_2024_PNAS_InVivo": "Feng 2024",
    "Hagel_2022_CART_PDAC": "Hagel 2023",
    "ICRAFT_PMID33589527": "Hou 2021",
    "Pech_2019_eLife_NK": "Pech 2019",
    "Sheffer_2021_NatGenet_NK": "Sheffer 2021",
    "ICRAFT_PMID29301958": "Pan 2018",
    "Freeman_PMID31509742": "Freeman 2019",
    "Dubrot_2022_NatImmunol": "Dubrot 2022",
    "ICRAFT_PMID28783722": "Patel 2017",
    "Zhang_2022_Nature_D10": "Zhang 2022",
    "Larson_2022_CART_SolidTumor": "Larson 2022",
    "Wang_2021_CancerDisc_CART": "Wang 2021",
    "ICRAFT_PMID31830245": "Dufva 2020",
    "ICRAFT_PMID35370290": "Yan 2022",
}

P0_AUTHOR_YEAR = {
    39592459: "Mikolajewicz 2024 (CT2A)",
    38091953: "Dufva 2023 (Blood NK)",
    37732732: "Herzfeldt 2023 (HCT116)",
    38355622: "Liu 2024 (H929)",
    40929270: "Liu 2025 (MB49)",
}


def _beeswarm_offsets(y_vals: np.ndarray, y_tol: float = 2.6, step: float = 0.048, max_dx: float = 0.24) -> np.ndarray:
    """Deterministic 1D horizontal dodge so overlapping points near 0% separate cleanly."""
    order = np.argsort(y_vals, kind="mergesort")
    placed_y: list[float] = []
    placed_x: list[float] = []
    candidates = [0.0]
    k = 1
    while k * step <= max_dx + 1e-9:
        candidates.extend([k * step, -k * step])
        k += 1

    offsets = np.zeros_like(y_vals, dtype=float)
    for idx in order:
        yi = float(y_vals[idx])
        chosen = 0.0
        for cand in candidates:
            collision = False
            for py, px in zip(placed_y, placed_x):
                if abs(yi - py) < y_tol and abs(cand - px) < step * 0.92:
                    collision = True
                    break
            if not collision:
                chosen = cand
                break
        else:
            # Fallback to least crowded slot if dense cluster exceeds max_dx
            chosen = min(
                candidates,
                key=lambda c: sum(1 for py, px in zip(placed_y, placed_x) if abs(yi - py) < y_tol and abs(c - px) < step * 0.92),
            )
        placed_y.append(yi)
        placed_x.append(chosen)
        offsets[idx] = chosen
    return offsets


def make_fig4_v2():
    fig, spec = new_figure("double", height_mm=106, preset="journal", constrained=True)
    gs = fig.add_gridspec(
        3, 2,
        height_ratios=[0.78, 1.24, 0.10],
        width_ratios=[1.18, 1.0],
    )
    ax_a = fig.add_subplot(gs[0:2, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])
    ax_leg = fig.add_subplot(gs[2, :])

    loso_al = (
        pd.read_csv(T_HARD / "loso_alarm_studies.csv")
        .assign(label=lambda d: d["study"].map(LOSO_AUTHOR_YEAR))
        .sort_values(["alarm", "non_alarm"], ascending=[False, False])
        .reset_index(drop=True)
    )
    p0_al = (
        pd.read_csv(T_HARD / "p0_alarm_studies.csv")
        .assign(label=lambda d: d["study"].map(P0_AUTHOR_YEAR))
        .sort_values(["alarm", "non_alarm"], ascending=[False, False])
        .reset_index(drop=True)
    )
    p0_blind_all = pd.read_csv(ROOT / "results/tables/p0_p1/p0_external_studies.csv")
    p0_blind = p0_blind_all[p0_blind_all["scope"] == "primary"].reset_index(drop=True)

    n_loso = len(loso_al)
    n_p0 = len(p0_al)

    # ------------------------------------------------------------------
    # Panel a (Hero): Full-range paired reversal rates + aligned 0-15% zoom
    # ------------------------------------------------------------------
    labels_a = list(loso_al["label"]) + list(p0_al["label"])
    non_a = np.r_[100.0 * loso_al["non_alarm"].to_numpy(), 100.0 * p0_al["non_alarm"].to_numpy()]
    alm_a = np.r_[100.0 * loso_al["alarm"].to_numpy(), 100.0 * p0_al["alarm"].to_numpy()]
    ya = np.arange(len(labels_a), dtype=float)

    split_y = n_loso - 0.5
    ylim_hi, ylim_lo = len(labels_a) - 0.25, -0.85

    # Quiet neutral background for external P0 rows (no legend swatch)
    state_bands(ax_a, [(split_y, ylim_hi)], color=FILL_GREY, alpha=0.95, orient="y")
    reference_line(ax_a, "hline", value=split_y, color=LINE_GREY, lw=0.65, ls="--")
    reference_line(ax_a, "vline", value=0.0, color=FAINT_GREY, lw=0.5, ls="-")

    for i in range(len(ya)):
        ax_a.plot([non_a[i], alm_a[i]], [ya[i], ya[i]], color=FAINT_GREY, lw=0.8, zorder=2)

    ax_a.scatter(
        non_a, ya,
        s=15, color=LINE_GREY, edgecolors="white", linewidths=0.3,
        zorder=3, label="Non-alarm sensitizers",
    )
    ax_a.scatter(
        alm_a, ya,
        s=17, color=CT["risk"], marker="D", edgecolors="white", linewidths=0.3,
        zorder=4, label="Bidirectional alarm",
    )

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(labels_a)
    ax_a.set_ylim(ylim_hi, ylim_lo)
    xlim_a = (-3.2, 78.5)
    ax_a.set_xlim(*xlim_a)
    ax_a.set_xlabel(r"Held-out or external reversal rate ($Z \geq +2$, %)")
    clean_axes(ax_a, grid_axis="x")

    # Determine first row index from which all remaining studies lie within <= 15%
    row_max = np.maximum(non_a, alm_a)
    outside_idx = np.where(row_max > 15.0)[0]
    zoom_start = int(outside_idx.max()) + 1 if outside_idx.size else 0
    z_ylo = zoom_start - 0.45
    z_yhi = len(labels_a) - 0.40

    # Dashed bounding box around 0-15% across rows `zoom_start..end`
    box_x0, box_x1 = -0.8, 15.0
    rect_src = Rectangle(
        (box_x0, z_ylo),
        box_x1 - box_x0,
        z_yhi - z_ylo,
        fill=False,
        edgecolor=LINE_GREY,
        lw=0.65,
        ls="--",
        zorder=5,
    )
    ax_a.add_patch(rect_src)

    # Row-aligned 0-15% zoom inset occupying the right whitespace of rows `zoom_start..end`
    zx_data0, zx_data1 = 26.0, 77.2
    fx0 = (zx_data0 - xlim_a[0]) / (xlim_a[1] - xlim_a[0])
    fx1 = (zx_data1 - xlim_a[0]) / (xlim_a[1] - xlim_a[0])
    fy_bot = (ylim_hi - z_yhi) / (ylim_hi - ylim_lo)
    fy_top = (ylim_hi - z_ylo) / (ylim_hi - ylim_lo)

    ax_zoom = ax_a.inset_axes([fx0, fy_bot, fx1 - fx0, fy_top - fy_bot])
    ax_zoom.set_facecolor("white")
    state_bands(ax_zoom, [(split_y, z_yhi)], color=FILL_GREY, alpha=0.95, orient="y")
    reference_line(ax_zoom, "hline", value=split_y, color=LINE_GREY, lw=0.65, ls="--")
    reference_line(ax_zoom, "vline", value=0.0, color=FAINT_GREY, lw=0.5, ls="-")

    idx_z = np.arange(zoom_start, len(ya))
    for i in idx_z:
        ax_zoom.plot([non_a[i], alm_a[i]], [ya[i], ya[i]], color=FAINT_GREY, lw=0.8, zorder=2)
    ax_zoom.scatter(non_a[idx_z], ya[idx_z], s=15, color=LINE_GREY, edgecolors="white", linewidths=0.3, zorder=3)
    ax_zoom.scatter(alm_a[idx_z], ya[idx_z], s=17, color=CT["risk"], marker="D", edgecolors="white", linewidths=0.3, zorder=4)

    ax_zoom.set_xlim(-0.8, 15.6)
    ax_zoom.set_ylim(z_yhi, z_ylo)
    ax_zoom.set_xticks([0, 5, 10, 15])
    ax_zoom.set_xticklabels(["0", "5", "10", "15%"])
    ax_zoom.xaxis.tick_top()
    ax_zoom.tick_params(axis="x", labelsize=spec.tick, length=2.0, width=0.5, pad=1.5)
    ax_zoom.tick_params(axis="y", left=False, labelleft=False)
    ax_zoom.grid(axis="x", ls="--", lw=0.35, alpha=0.30, zorder=0)
    for sp in ax_zoom.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.6)
        sp.set_edgecolor(LINE_GREY)

    ax_zoom.text(
        15.1, 9.2,
        "0–15% zoom",
        ha="right", va="center", fontsize=spec.tick, color=TEXT_SOFT,
    )
    ax_zoom.text(
        15.1, split_y - 0.45,
        f"Internal LOSO (n = {n_loso})",
        ha="right", va="bottom", fontsize=spec.tick, color=INK,
    )
    ax_zoom.text(
        15.1, z_yhi - 0.45,
        f"External P0 (n = {n_p0})",
        ha="right", va="bottom", fontsize=spec.tick, color=INK,
    )

    for y_corner, z_axes_y in [(z_ylo, 1.0), (z_yhi, 0.0)]:
        con = ConnectionPatch(
            xyA=(box_x1, y_corner), coordsA=ax_a.transData,
            xyB=(0.0, z_axes_y), coordsB=ax_zoom.transAxes,
            color=LINE_GREY, lw=0.55, ls="--", zorder=4,
        )
        ax_a.add_artist(con)

    # ------------------------------------------------------------------
    # Panel b: 3-row horizontal paired-difference dot plot (mean +/- 1 SE)
    # Neutral dark ink across all rows so colour does not imply significance
    # ------------------------------------------------------------------
    d_loso = 100.0 * (loso_al["alarm"].to_numpy() - loso_al["non_alarm"].to_numpy())
    d_p0_v3 = 100.0 * (p0_al["alarm"].to_numpy() - p0_al["non_alarm"].to_numpy())
    d_p0_bl = 100.0 * (p0_blind["alarm_rate"].to_numpy() - p0_blind["other_rate"].to_numpy())

    rows_b = [
        (f"Internal LOSO (n = {n_loso})", d_loso),
        ("External P0 v3", d_p0_v3),
        ("Initial blind P0", d_p0_bl),
    ]
    yb = np.arange(len(rows_b), dtype=float)
    means_b = np.array([arr.mean() for _, arr in rows_b])
    ses_b = np.array([arr.std(ddof=1) / np.sqrt(arr.size) for _, arr in rows_b])

    reference_line(ax_b, "vline", value=0.0, color=INK, lw=0.75, ls="--")
    for i, (m_val, se_val) in enumerate(zip(means_b, ses_b)):
        ax_b.plot([m_val - se_val, m_val + se_val], [yb[i], yb[i]], color=INK, lw=1.0, zorder=3)
        ax_b.scatter([m_val], [yb[i]], s=22, color=INK, edgecolors="white", linewidths=0.35, zorder=4)
        txt_b = f"{m_val:+.1f}".replace("-", "−")
        ax_b.text(
            m_val + se_val + 0.48, yb[i], txt_b,
            ha="left", va="center", fontsize=spec.tick, color=INK,
        )

    # Thin bracket uniting rows 1 & 2 as the SAME 5 external P0 studies
    bx0, bx1 = 8.4, 8.95
    by_top, by_bot = 0.88, 2.12
    by_mid = 0.5 * (by_top + by_bot)
    ax_b.plot([bx0, bx1, bx1, bx0], [by_top, by_top, by_bot, by_bot], color=LINE_GREY, lw=0.65, zorder=2)
    ax_b.plot([bx1, bx1 + 0.35], [by_mid, by_mid], color=LINE_GREY, lw=0.65, zorder=2)
    ax_b.text(
        bx1 + 0.55, by_mid,
        f"Same external\ncohort (n = {n_p0})",
        ha="left", va="center", fontsize=spec.tick, color=TEXT_SOFT, linespacing=1.18,
    )

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r[0] for r in rows_b])
    ax_b.set_ylim(2.55, -0.58)
    ax_b.set_xlim(-6.2, 18.2)
    ax_b.set_xticks([-5, 0, 5, 10, 15])
    ax_b.set_xlabel("Reversal rate difference (percentage points)")
    clean_axes(ax_b, grid_axis="x")

    # ------------------------------------------------------------------
    # Panel c: Two primary distributions with strict 3-of-18 subset highlighted
    # ------------------------------------------------------------------
    tr_null = pd.read_csv(T_CLEAN / "temporal_replay_null_audit.csv")
    tr_null_c = tr_null[tr_null.method == "Core"].set_index("stratum")
    tr_pct = pd.read_csv(T_CLEAN / "temporal_rank_percentiles.csv")
    tr_pct_c = tr_pct[tr_pct.method == "Core"]

    k_pre = "pre2023_已知早期阳性"
    k_new = "2024plus_新增收录(含早期文献共现,非纯新)"
    k_str = "2024plus_严格无早期检索信号"

    df_pre = tr_pct_c[tr_pct_c.stratum == k_pre].sort_values("percentile").reset_index(drop=True)
    df_new = tr_pct_c[tr_pct_c.stratum == k_new].sort_values("percentile").reset_index(drop=True)
    strict_genes = set(tr_pct_c[tr_pct_c.stratum == k_str]["gene"])
    if not strict_genes <= set(df_new["gene"]):
        raise ValueError("Strict subset genes must be contained in 2024+ independent positives")

    n_pre, n_new, n_str = len(df_pre), len(df_new), len(strict_genes)
    hits_pre = int(tr_null_c.loc[k_pre, "top100_hits"])
    hits_new = int(tr_null_c.loc[k_new, "top100_hits"])
    hits_str = int(tr_null_c.loc[k_str, "top100_hits"])

    reference_line(ax_c, "hline", value=50.0, color=LINE_GREY, lw=0.65, ls="--")
    reference_line(ax_c, "hline", value=0.0, color=FAINT_GREY, lw=0.5, ls=":")

    for idx_g, (sub_df, base_col, n_tot, h_cnt) in enumerate([
        (df_pre, CT["study"], n_pre, hits_pre),
        (df_new, CT["teal"], n_new, hits_new),
    ]):
        vals = sub_df["percentile"].to_numpy(dtype=float)
        q1, med, q3 = np.percentile(vals, [25, 50, 75])
        iqr = q3 - q1
        lo = max(vals.min(), q1 - 1.5 * iqr)
        hi = min(vals.max(), q3 + 1.5 * iqr)

        ax_c.vlines(idx_g, lo, hi, color=INK, lw=0.75, zorder=2)
        ax_c.bar(idx_g, q3 - q1, bottom=q1, width=0.40, facecolor="white", edgecolor=INK, lw=0.75, zorder=3)
        ax_c.hlines(med, idx_g - 0.20, idx_g + 0.20, color=base_col, lw=1.5, zorder=5)

        dx = _beeswarm_offsets(vals, y_tol=2.8, step=0.044, max_dx=0.22)
        xs = np.full(vals.size, float(idx_g)) + dx

        if idx_g == 0:
            ax_c.scatter(xs, vals, s=14, color=base_col, alpha=0.84, edgecolors="white", linewidths=0.28, zorder=4)
        else:
            is_str = sub_df["gene"].isin(strict_genes).to_numpy()
            ax_c.scatter(
                xs[~is_str], vals[~is_str],
                s=14, color=base_col, alpha=0.84, edgecolors="white", linewidths=0.28, zorder=4,
            )
            # Open orange rings marking the 3 strict genes inside the 18-gene distribution
            ax_c.scatter(
                xs[is_str], vals[is_str],
                s=28, facecolor="white", edgecolor=CT["model"], linewidths=1.25, zorder=6,
            )
            # Subtle leader lines to side annotation (no extra floating circle)
            str_pts = sorted(zip(xs[is_str], vals[is_str]), key=lambda p: p[1])
            tx_str, ty_str = 1.33, 54.5
            for px, py in str_pts:
                ax_c.plot([px + 0.045, tx_str - 0.04], [py, ty_str], color=CT["model"], lw=0.55, alpha=0.72, zorder=4)
            ax_c.text(
                tx_str, ty_str,
                f"Strict subset\n({n_str} of {n_new})\nTop-100: {hits_str}/{n_str}",
                ha="left", va="center", fontsize=spec.tick, color=TEXT_SOFT, linespacing=1.22,
            )

        ax_c.text(
            idx_g, 105.5,
            f"Top-100: {h_cnt}/{n_tot}",
            ha="center", va="bottom", fontsize=spec.tick, color=INK,
        )

    ax_c.text(2.02, 1.8, "0% = best rank", ha="right", va="bottom", fontsize=spec.tick, color=TEXT_SOFT)

    ax_c.set_xticks([0, 1])
    ax_c.set_xticklabels([f"Pre-2023 known\n(n = {n_pre})", f"2024+ independent\n(n = {n_new})"])
    ax_c.set_xlim(-0.46, 2.08)
    ax_c.set_ylim(-5.5, 119.0)
    ax_c.set_yticks([0, 25, 50, 75, 100])
    ax_c.set_ylabel("2022 replay rank pct. (%)")
    clean_axes(ax_c, grid_axis="y")

    hs_a, ls_a = ax_a.get_legend_handles_labels()
    shared_legend(fig, handles=hs_a, labels=ls_a, ax=ax_leg, ncol=2)

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a, ax_b, ax_c])
    export_1to1("Fig4_v2", fig, spec)


if __name__ == "__main__":
    make_fig4_v2()
