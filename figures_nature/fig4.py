"""Figure 4 (180 x 102 mm, 1:1 double-column):
Unified-scoring bidirectional-alarm audit across 16 internal LOSO studies and
5 external P0 studies, paired with gene-level 2022 temporal replay distributions.

Design refinements aligned with reference comparisons (Lord et al., eLife 2020
Fig. 1C & Fig. 3B,D) and `nature-figure-production`:
  * Panel `a`: Unifies all 16 internal studies and 5 external P0 studies into
    publication "Author Year" citations, shades the independent external P0 cohort
    in validation teal (reserving brick-red strictly for bidirectional alarms),
    and directly labels internal (n = 16) vs external (n = 5) zones in-panel.
  * Panel `b`: Reuses Panel `a`'s exact visual grammar (grey circle = non-alarm
    -> red diamond = bidirectional alarm, ordered consistently left-to-right)
    with study-level +/- 1 SE intervals across one shared percentage scale.
  * Panel `c`: Respects the n < 20 distribution gate (`panels.md` §2): draws
    Tukey 1.5xIQR boxes + all individual genes for n = 34 and n = 18, and raw
    observations + bold median line only for the n = 3 strict stratum.
"""

from __future__ import annotations
import numpy as np
import pandas as pd

from nature_style import (
    new_figure,
    clean_axes,
    label_panels,
    shared_legend,
    reference_line,
    lighten,
)
from nature_panels import state_bands
from theme_ct import (
    CT,
    INK,
    TEXT_SOFT,
    LINE_GREY,
    FAINT_GREY,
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


def make_fig4():
    fig, spec = new_figure("double", height_mm=102, preset="journal", constrained=True)
    gs = fig.add_gridspec(
        3, 2,
        height_ratios=[0.94, 1.08, 0.11],
        width_ratios=[1.15, 1.0],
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

    # ------------------------------------------------------------------
    # Panel a (Hero): Per-study paired reversal rates (16 LOSO + 5 P0)
    # ------------------------------------------------------------------
    labels_a = list(loso_al["label"]) + list(p0_al["label"])
    non_a = np.r_[100.0 * loso_al["non_alarm"].to_numpy(), 100.0 * p0_al["non_alarm"].to_numpy()]
    alm_a = np.r_[100.0 * loso_al["alarm"].to_numpy(), 100.0 * p0_al["alarm"].to_numpy()]
    ya = np.arange(len(labels_a))

    state_bands(
        ax_a,
        [(15.5, 20.6)],
        color=CT["teal"],
        alpha=0.10,
        orient="y",
        label="Independent external validation (P0)",
    )
    reference_line(ax_a, "hline", value=15.5, color=CT["teal"], lw=0.7, ls="--")
    reference_line(ax_a, "vline", value=0.0, color=FAINT_GREY, lw=0.5, ls="-")

    warm_conn = lighten(CT["risk"], 0.42)
    for i in range(len(ya)):
        c_line = warm_conn if alm_a[i] > non_a[i] + 1e-6 else FAINT_GREY
        lw_i = 0.95 if alm_a[i] > non_a[i] + 1e-6 else 0.75
        ax_a.plot([non_a[i], alm_a[i]], [ya[i], ya[i]], color=c_line, lw=lw_i, zorder=2)

    ax_a.scatter(
        non_a, ya,
        s=16, color=LINE_GREY, edgecolors="white", linewidths=0.3,
        zorder=3, label="Non-alarm sensitizers",
    )
    ax_a.scatter(
        alm_a, ya,
        s=18, color=CT["risk"], marker="D", edgecolors="white", linewidths=0.3,
        zorder=4, label="Bidirectional alarm",
    )

    loso_non_m, loso_alm_m = float(100.0 * loso_al["non_alarm"].mean()), float(100.0 * loso_al["alarm"].mean())
    p0_non_m, p0_alm_m = float(100.0 * p0_al["non_alarm"].mean()), float(100.0 * p0_al["alarm"].mean())

    ax_a.text(
        75.5, 10.2,
        f"Internal holdout (LOSO, n = 16)\nMean: {loso_non_m:.1f}% → {loso_alm_m:.1f}%",
        ha="right", va="center", fontsize=spec.tick, color=TEXT_SOFT, linespacing=1.28,
    )
    ax_a.text(
        75.5, 18.0,
        f"External studies (P0, n = 5)\nMean: {p0_non_m:.1f}% → {p0_alm_m:.1f}%",
        ha="right", va="center", fontsize=spec.tick, color="#006B5F", linespacing=1.28,
    )

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(labels_a)
    ax_a.invert_yaxis()
    ax_a.set_xlim(-3.2, 78.0)
    ax_a.set_xlabel(r"Held-out or external reversal rate ($Z \geq +2$, %)")
    clean_axes(ax_a, grid_axis="x")

    # ------------------------------------------------------------------
    # Panel b: Paired Non-alarm -> Alarm mean (+/- SE) across 3 regimes
    # Reuses Panel a's grey-circle -> red-diamond vocabulary on one % axis
    # ------------------------------------------------------------------
    regime_arrays = [
        ("Internal LOSO\n(n = 16)", 100.0 * loso_al["non_alarm"].to_numpy(), 100.0 * loso_al["alarm"].to_numpy()),
        ("External P0 v3\n(n = 5)", 100.0 * p0_al["non_alarm"].to_numpy(), 100.0 * p0_al["alarm"].to_numpy()),
        ("Initial blind P0\n(n = 5)", 100.0 * p0_blind["other_rate"].to_numpy(), 100.0 * p0_blind["alarm_rate"].to_numpy()),
    ]

    centers_b = np.array([0.25, 1.48, 2.71])
    dx_b = 0.22
    state_bands(ax_b, [(0.865, 3.34)], color=CT["teal"], alpha=0.09, orient="x")
    reference_line(ax_b, "vline", value=0.865, color=CT["teal"], lw=0.65, ls="--")
    reference_line(ax_b, "zero", color=FAINT_GREY, lw=0.5, ls="-")

    for idx_r, (rlab, arr_non, arr_alm) in enumerate(regime_arrays):
        xc = centers_b[idx_r]
        x0, x1 = xc - dx_b, xc + dx_b
        m0, m1 = float(arr_non.mean()), float(arr_alm.mean())
        se0 = float(arr_non.std(ddof=1) / np.sqrt(arr_non.size))
        se1 = float(arr_alm.std(ddof=1) / np.sqrt(arr_alm.size))

        # Quiet anchor bars to zero + +/- 1 SE intervals
        ax_b.bar(
            [x0, x1], [m0, m1], width=0.28,
            color=[lighten(LINE_GREY, 0.55), lighten(CT["risk"], 0.62)],
            edgecolor="none", zorder=1,
        )
        ax_b.vlines(x0, max(0.0, m0 - se0), m0 + se0, color=LINE_GREY, lw=0.85, zorder=3)
        ax_b.vlines(x1, max(0.0, m1 - se1), m1 + se1, color=CT["risk"], lw=0.85, zorder=3)

        # Paired slope & identical markers from Panel a (Non-alarm -> Alarm)
        s_col = CT["risk"] if m1 > m0 + 0.5 else INK
        ax_b.plot([x0, x1], [m0, m1], color=s_col, lw=1.25, zorder=4)
        ax_b.scatter([x0], [m0], s=24, color=LINE_GREY, edgecolors="white", linewidths=0.35, zorder=5)
        ax_b.scatter([x1], [m1], s=26, color=CT["risk"], marker="D", edgecolors="white", linewidths=0.35, zorder=6)

        # Centered mean labels directly above each +/- 1 SE whisker (zero horizontal collision)
        ax_b.text(x0, m0 + se0 + 0.45, f"{m0:.1f}%", ha="center", va="bottom", fontsize=spec.tick, color=TEXT_SOFT)
        ax_b.text(x1, m1 + se1 + 0.45, f"{m1:.1f}%", ha="center", va="bottom", fontsize=spec.tick, color=CT["risk"])

        diff_pp = m1 - m0
        d_col = CT["risk"] if diff_pp > 2.0 else TEXT_SOFT
        ax_b.text(xc, 21.8, f"{diff_pp:+.1f} pp", ha="center", va="top", fontsize=spec.tick, color=d_col)

    ax_b.set_xticks(centers_b)
    ax_b.set_xticklabels([r[0] for r in regime_arrays])
    ax_b.set_xlim(-0.38, 3.34)
    ax_b.set_ylim(-0.6, 23.2)
    ax_b.set_yticks([0, 5, 10, 15, 20])
    ax_b.set_ylabel("Study-equal reversal rate (%)")
    clean_axes(ax_b, grid_axis="y")

    # ------------------------------------------------------------------
    # Panel c: Gene-level 2022 temporal replay percentiles (Tukey box + points;
    # raw points + median bar only for n = 3 strict group)
    # ------------------------------------------------------------------
    tr_null = pd.read_csv(T_CLEAN / "temporal_replay_null_audit.csv")
    tr_null_c = tr_null[tr_null.method == "Core"].reset_index(drop=True)
    tr_pct = pd.read_csv(T_CLEAN / "temporal_rank_percentiles.csv")
    tr_pct_c = tr_pct[tr_pct.method == "Core"]

    strata_keys = [
        "pre2023_已知早期阳性",
        "2024plus_新增收录(含早期文献共现,非纯新)",
        "2024plus_严格无早期检索信号",
    ]
    strata_labs = ["Pre-2023\n(n = 34)", "2024+ new\n(n = 18)", "2024+ strict\n(n = 3)"]
    strata_cols = [CT["study"], CT["teal"], CT["model"]]

    reference_line(ax_c, "hline", value=50.0, color=LINE_GREY, lw=0.65)
    rng = np.random.default_rng(2026)
    for idx, (sk, sc_col) in enumerate(zip(strata_keys, strata_cols)):
        vals = tr_pct_c[tr_pct_c.stratum == sk]["percentile"].to_numpy(dtype=float)
        if vals.size >= 5:
            q1, med, q3 = np.percentile(vals, [25, 50, 75])
            iqr = q3 - q1
            lo = max(vals.min(), q1 - 1.5 * iqr)
            hi = min(vals.max(), q3 + 1.5 * iqr)
            ax_c.vlines(idx, lo, hi, color=INK, lw=0.75, zorder=2)
            ax_c.bar(idx, q3 - q1, bottom=q1, width=0.34, facecolor="white", edgecolor=INK, lw=0.75, zorder=3)
            ax_c.hlines(med, idx - 0.17, idx + 0.17, color=sc_col, lw=1.5, zorder=5)
            jit = rng.uniform(-0.11, 0.11, size=vals.size)
        else:
            # Exact 3 raw genes + median bar only (no box/whiskers for n = 3)
            med = float(np.median(vals))
            ax_c.hlines(med, idx - 0.18, idx + 0.18, color=sc_col, lw=1.6, zorder=5)
            jit = np.array([-0.09, 0.0, 0.09])
            vals = np.sort(vals)

        ax_c.scatter(
            np.full(vals.size, idx) + jit, vals,
            s=14 if vals.size > 5 else 18,
            color=sc_col, alpha=0.82 if vals.size > 5 else 0.92,
            edgecolors="white", linewidths=0.3, zorder=4,
        )
        ax_c.text(
            idx + 0.21, med, f"{med:.1f}%",
            ha="left", va="center", fontsize=spec.tick, color=sc_col,
        )

        p0_prob = 100.0 * float(tr_null_c.loc[idx, "random_prob_zero_hits"])
        obs_h = int(tr_null_c.loc[idx, "top100_hits"])
        n_pos = int(tr_null_c.loc[idx, "n_positives"])
        ax_c.text(
            idx, 106.0,
            f"Top-100: {obs_h}/{n_pos}\nP(0) = {p0_prob:.0f}%",
            ha="center", va="bottom", fontsize=spec.tick, color=TEXT_SOFT, linespacing=1.18,
        )

    ax_c.set_xticks(np.arange(3))
    ax_c.set_xticklabels(strata_labs)
    ax_c.set_xlim(-0.48, 2.58)
    ax_c.set_ylim(-5, 136)
    ax_c.set_yticks([0, 25, 50, 75, 100])
    ax_c.set_ylabel("2022 replay rank pct. (%)")
    clean_axes(ax_c, grid_axis="y")

    hs_a, ls_a = ax_a.get_legend_handles_labels()
    shared_legend(fig, handles=hs_a, labels=ls_a, ax=ax_leg, ncol=3)

    if fig.get_layout_engine() is not None:
        fig.get_layout_engine().set(h_pad=0.05, w_pad=0.05, rect=(0.0, 0.0, 1.0, 0.95))
    label_panels(fig, [ax_a, ax_b, ax_c])
    export_1to1("Fig4", fig, spec)


if __name__ == "__main__":
    make_fig4()
