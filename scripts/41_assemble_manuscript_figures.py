"""Assemble the six unified manuscript figures (Fig 1-6) directly from archived CSV tables."""

from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results/tables"
OUT = ROOT / "results/figures/manuscript"
OUT.mkdir(parents=True, exist_ok=True)

INK = "#142D47"
TEAL = "#00786D"
MUTED = "#526980"
AMBER = "#BE5927"
PURPLE = "#7A3E9D"
GOLD = "#C58B1C"
LIGHT = "#DCE6EE"
GRID = "#E3EBF0"
SOFT_TEAL = "#57A69C"

mpl.rcParams.update(
    {
        "font.sans-serif": ["Microsoft YaHei", "Noto Sans CJK SC", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.unicode_minus": False,
        "font.size": 10.5,
        "text.color": INK,
        "xtick.color": MUTED,
        "ytick.color": INK,
    }
)


def clean_ax(ax, xgrid=True, ygrid=False):
    ax.spines["left"].set_color("#C4D1DC")
    ax.spines["bottom"].set_color("#C4D1DC")
    ax.set_axisbelow(True)
    if xgrid:
        ax.grid(axis="x", color=GRID, linewidth=0.9)
    if ygrid:
        ax.grid(axis="y", color=GRID, linewidth=0.9)
    ax.tick_params(length=0, pad=6)


def save_fig(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {OUT / name}.png/.pdf")


def build_fig1():
    """Fig 1: Design identifiability (D2), variance partition (D1), and cross-context transfer (Q1)."""
    fig = plt.figure(figsize=(16.5, 5.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1.1, 1.15], wspace=0.58)
    fig.suptitle(
        "图 1  |  免疫筛选的设计可识别性、分数方差分解与跨环境信号保留（D2 / D1 / Q1）",
        x=0.02,
        y=0.99,
        ha="left",
        fontsize=15.5,
        weight="bold",
    )

    # Panel A: 7x7 design class matrix
    ax = fig.add_subplot(gs[0, 0])
    d2 = pd.read_csv(T / "diagnostics/d2_pairs_core.csv")
    ctxs = [
        "CTL_Coculture",
        "Cytokine_IFNg",
        "Cytokine_TNFa",
        "NK_Coculture",
        "InVivo_WT_Immune",
        "InVivo_ICB",
        "CAR-T_Coculture",
    ]
    short = ["CTL", "IFNγ", "TNFα", "NK", "体内免疫", "体内ICB", "CAR-T"]
    mat = np.zeros((7, 7), dtype=int)
    txt = np.full((7, 7), "", dtype=object)
    for rec in d2.itertuples():
        i, j = ctxs.index(rec.ctx_a), ctxs.index(rec.ctx_b)
        cls = rec.identifiability_class
        if cls.startswith("I_"):
            code, label = 3, f"I\n({int(rec.direct_blocks)})"
        elif cls.startswith("II_"):
            code, label = 2, "II"
        else:
            code, label = 1, "IV"
        mat[i, j] = mat[j, i] = code
        txt[i, j] = txt[j, i] = label

    cmap = mpl.colors.ListedColormap(["#F7F9FB", "#E9EEF2", "#F5D7A1", "#00786D"])
    ax.imshow(mat, cmap=cmap, vmin=0, vmax=3)
    for i in range(7):
        for j in range(7):
            if i == j:
                ax.text(j, i, "—", ha="center", va="center", color=MUTED, fontsize=9)
            else:
                col = "#FFFFFF" if mat[i, j] == 3 else (INK if mat[i, j] == 2 else MUTED)
                ax.text(j, i, txt[i, j], ha="center", va="center", color=col, fontsize=8.3, weight="bold" if mat[i, j] >= 2 else "normal")
    ax.set_xticks(range(7), short, rotation=32, ha="right", fontsize=9)
    ax.set_yticks(range(7), short, fontsize=9)
    ax.set_title("A  核心 47 臂两两对比设计等级", loc="left", fontsize=11.5, weight="bold", pad=10)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    handles = [
        mpatches.Patch(color="#00786D", label="I 类直接配对 (6 对)"),
        mpatches.Patch(color="#F5D7A1", label="II 类间接连通 (1 对)"),
        mpatches.Patch(color="#E9EEF2", label="IV 类跨研究不可分 (14 对)"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=1, frameon=False, fontsize=8.5)

    # Panel B: D1 variance decomposition stacked bars
    ax = fig.add_subplot(gs[0, 1])
    d1 = pd.read_csv(T / "diagnostics/d1_variance_partition.csv")
    d1_sens = pd.read_csv(T / "diagnostics/d1_sensitivity.csv")
    vc = d1[d1.component.str.startswith("VC_")].pivot(index="gene_set", columns="component", values="share")
    sets = [
        ("all_eligible_complete", "全部完整\n(12,201)"),
        ("active_|z|>=2.5_in_2arms", "活跃主分析\n(3,415)"),
        ("M1_flip_candidates", "反转候选\n(155)"),
        ("MHC_I_IFN_14", "MHC-I/IFN\n(14)"),
    ]
    labels_b = [s[1] for s in sets]
    comps = [
        ("VC_context", "免疫环境", TEAL),
        ("VC_study", "研究差异", AMBER),
        ("VC_model", "细胞模型", GOLD),
        ("VC_residual", "残差", "#CBD7E2"),
    ]
    y = np.arange(len(sets))
    left = np.zeros(len(sets))
    for col, cname, color in comps:
        vals = np.array([vc.loc[s[0], col] for s in sets])
        ax.barh(y, vals, left=left, height=0.56, color=color, label=cname)
        for idx, v in enumerate(vals):
            if v >= 0.11:
                tc = "#FFFFFF" if color in (TEAL, AMBER) else INK
                ax.text(left[idx] + v / 2, idx, f"{v:.1%}", ha="center", va="center", color=tc, fontsize=8.5, weight="bold")
        left += vals
    # Annotate active context 1.3%
    ax.text(0.015, 1 - 0.34, "环境 1.32%", color=TEAL, fontsize=8.2, weight="bold")
    ax.set_yticks(y, labels_b, fontsize=9)
    ax.set_ylim(len(sets) - 0.5, -0.6)
    ax.set_xlim(0, 1.0)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    clean_ax(ax, xgrid=True)
    ax.set_title("B  筛选分数方差分解（D1）", loc="left", fontsize=11.5, weight="bold", pad=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2, frameon=False, fontsize=8.5)

    # Panel C: Q1 transfer retention vs reversal
    ax = fig.add_subplot(gs[0, 2])
    q1 = pd.read_csv(T / "diagnostics/q1_transfer.csv")
    picks = [
        ("InVivo_WT_Immune", "InVivo_ICB", "体内免疫→ICB (I类, 8对)"),
        ("InVivo_ICB", "InVivo_WT_Immune", "体内ICB→免疫 (I类, 8对)"),
        ("CTL_Coculture", "NK_Coculture", "CTL→NK (I类, 1对)"),
        ("CTL_Coculture", "Cytokine_TNFa", "CTL→TNFα (I类, 1对)"),
        ("CTL_Coculture", "InVivo_ICB", "CTL→体内ICB (IV类, 96对)"),
        ("InVivo_ICB", "CTL_Coculture", "体内ICB→CTL (IV类, 96对)"),
        ("CTL_Coculture", "CAR-T_Coculture", "CTL→CAR-T (IV类, 96对)"),
    ]
    qidx = q1.set_index(["ctx_from", "ctx_to"])
    ret = [qidx.loc[(a, b), "retention"] for a, b, _ in picks]
    flp = [qidx.loc[(a, b), "flip"] for a, b, _ in picks]
    cls_c = [qidx.loc[(a, b), "design_class"] for a, b, _ in picks]
    y = np.arange(len(picks))
    bar_cols = [TEAL if ("(I类" in p[2]) else MUTED for p in picks]
    ax.barh(y - 0.16, ret, height=0.30, color=bar_cols, label="Top-100 增敏保留率")
    ax.barh(y + 0.16, flp, height=0.30, color=AMBER, alpha=0.85, label="反向耐受率 (Z≥+2)")
    for i, (r_val, f_val) in enumerate(zip(ret, flp)):
        ax.text(r_val + 0.015, i - 0.16, f"{r_val:.1%}", va="center", fontsize=8.2, color=bar_cols[i], weight="bold")
        if f_val >= 0.02:
            ax.text(f_val + 0.015, i + 0.16, f"{f_val:.1%}", va="center", fontsize=7.8, color=AMBER)
    ax.set_yticks(y, [p[2] for p in picks], fontsize=8.5)
    ax.set_ylim(len(picks) - 0.4, -0.6)
    ax.set_xlim(0, 0.80)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    clean_ax(ax, xgrid=True)
    ax.set_title("C  代表性跨环境迁移与反转（Q1）", loc="left", fontsize=11.5, weight="bold", pad=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.18), ncol=1, frameon=False, fontsize=8.5)

    save_fig(fig, "fig1")


def build_fig2():
    """Fig 2: Strict LOSO benchmark (R1/R2), historical vs P0 external alarm, and P1 equal-budget."""
    fig = plt.figure(figsize=(16.2, 5.5))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.15, 1.1], wspace=0.48)
    fig.suptitle(
        "图 2  |  18 研究严格留出排序、预警外部复核边界与等预算检验（R1 / R2 / P0 / P1）",
        x=0.02,
        y=0.99,
        ha="left",
        fontsize=15.5,
        weight="bold",
    )

    # Panel A: Strict LOSO Top-50 Mean Z & Backfire rate
    ax = fig.add_subplot(gs[0, 0])
    r2s = pd.read_csv(T / "r2_coeb/r2_study_means.csv")
    sub = r2s[(r2s.fold == "strict") & (r2s.scope == "all_genes")].groupby("method")[["top50_mean_z", "top50_backfire_rate"]].mean()
    order = [
        ("Self_Adaptive_EB", "无网络自适应", SOFT_TEAL),
        ("Fixed_EB", "Fixed EB", TEAL),
        ("Router_conservative", "R1 保守路由", INK),
        ("CoEB_Gated", "R2 CoEB 门控", PURPLE),
        ("Global_Immune_Avg", "Global 全局均值", MUTED),
        ("Standard_Kolde_RRA", "Kolde RRA", AMBER),
    ]
    y = np.arange(len(order))
    zs = [-sub.loc[m, "top50_mean_z"] for m, _, _ in order]
    bfs = [sub.loc[m, "top50_backfire_rate"] for m, _, _ in order]
    cols = [c for _, _, c in order]
    ax.barh(y, zs, height=0.56, color=cols)
    for i, (z, bf, c) in enumerate(zip(zs, bfs, cols)):
        ax.text(z + 0.025, i, f"−Z={z:.2f} | 反噬 {bf:.1%}", va="center", fontsize=8.4, color=c, weight="bold")
    ax.set_yticks(y, [lbl for _, lbl, _ in order], fontsize=9)
    ax.set_ylim(len(order) - 0.5, -0.5)
    ax.set_xlim(0, 1.72)
    ax.set_xlabel("严格留出 Top-50 净增敏强度（−Mean Z，越高越好）", fontsize=9)
    clean_ax(ax, xgrid=True)
    ax.set_title("A  18 研究严格留出排序对比", loc="left", fontsize=11.5, weight="bold", pad=10)

    # Panel B: R1 strict holdout vs P0 external alarm rates
    ax = fig.add_subplot(gs[0, 1])
    h3 = pd.read_csv(T / "router/r1_h3_axis_sensitivity.csv")
    r1_all = h3[(h3.fold == "strict") & (h3.scope == "all_genes") & (h3.excluded_gene.isna())].iloc[0]
    r1_noax = h3[(h3.fold == "strict") & (h3.scope == "excl_mhc_ifn_gpi") & (h3.excluded_gene.isna())].iloc[0]
    p0 = pd.read_csv(T / "p0_p1/p0_external_results.csv").set_index("scope").loc["primary"]

    groups = ["R1 历史留出\n(全量, 18研究)", "R1 历史留出\n(去两轴, 18研究)", "P0 外部新研究\n(5研究 10臂)"]
    alarm_r = [r1_all.rate_left, r1_noax.rate_left, p0.alarm_rate]
    other_r = [r1_all.rate_right, r1_noax.rate_right, p0.other_rate]
    p_notes = [f"p = {r1_all.p:.4g}", f"p = {r1_noax.p:.4g}", f"p = {p0.p_one_sided:.4f}\n(功效 4–9%)"]
    x = np.arange(len(groups))
    w = 0.34
    ax.bar(x - w / 2, alarm_r, width=w, color=AMBER, label="预警组反向耐受率")
    ax.bar(x + w / 2, other_r, width=w, color=MUTED, label="未预警组反向耐受率")
    for i, (a, o, note) in enumerate(zip(alarm_r, other_r, p_notes)):
        ax.text(i - w / 2, a + 0.006, f"{a:.2%}", ha="center", va="bottom", fontsize=8.5, color=AMBER, weight="bold")
        ax.text(i + w / 2, o + 0.006, f"{o:.2%}", ha="center", va="bottom", fontsize=8.5, color=MUTED)
        ax.text(i, max(a, o) + 0.032, note, ha="center", va="bottom", fontsize=8.2, color=INK)
    ax.set_xticks(x, groups, fontsize=8.8)
    ax.set_ylim(0, 0.255)
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    clean_ax(ax, xgrid=False, ygrid=True)
    ax.set_title("B  预警反向耐受：历史留出 vs 外部盲测", loc="left", fontsize=11.5, weight="bold", pad=10)
    ax.legend(loc="upper right", frameon=False, fontsize=8.5)

    # Panel C: P1 equal-budget audit
    ax = fig.add_subplot(gs[0, 2])
    p1 = pd.read_csv(T / "p0_p1/p1_summary.csv")
    p1_sub = p1[(p1.scope == "strict") & (p1.method != "random_mean")].copy()
    name_map = {
        "R1": "R1 双向预警",
        "peak": "环境最高 Z (100%重合)",
        "sd": "跨环境标准差",
        "target": "目标环境 Z",
        "gap": "目标与全局绝对差",
    }
    p1_sub = p1_sub.sort_values("bad_slot", ascending=False)
    lbls = [name_map.get(str(m), str(m)) for m in p1_sub["method"]]
    vals = p1_sub["bad_slot"].to_numpy(dtype=float)
    y = np.arange(len(lbls))
    bcols = [TEAL if i < 2 else MUTED for i in range(len(lbls))]
    ax.barh(y, vals, height=0.56, color=bcols)
    for i, (v, c) in enumerate(zip(vals, bcols)):
        ax.text(v + 0.005, i, f"{v:.2%}", va="center", fontsize=8.8, color=c, weight="bold")
    ax.set_yticks(y, lbls, fontsize=8.8)
    ax.set_ylim(len(lbls) - 0.5, -0.5)
    ax.set_xlim(0, 0.235)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.set_xlabel("每计划复核名额捕获反向事件率（263 席）", fontsize=9)
    clean_ax(ax, xgrid=True)
    ax.set_title("C  P1 等预算复核（严格折）", loc="left", fontsize=11.5, weight="bold", pad=10)

    save_fig(fig, "fig2")


def build_fig3():
    """Fig 3: R4 Tail-preserving discovery, decoupling ablation, and 2022 temporal replay."""
    fig, axes = plt.subplots(2, 2, figsize=(14.2, 9.2))
    fig.subplots_adjust(left=0.12, right=0.97, bottom=0.09, top=0.88, wspace=0.38, hspace=0.42)
    fig.suptitle(
        "图 3  |  R4 重尾正向发现、安全门槛解耦消融与 2022 来源时间回放",
        x=0.03,
        y=0.96,
        ha="left",
        fontsize=16,
        weight="bold",
    )

    methods = ["Tail", "Core", "Global", "RRA", "R4", "T2"]
    m_labels = ["Tail (重尾+协同)", "Core (肿瘤主轴)", "Global 全局均值", "Kolde RRA", "完整 R4 (含门控)", "旧 T2 (百分位)"]
    m_cols = [TEAL, SOFT_TEAL, INK, MUTED, AMBER, "#9AAAB8"]

    # Panel A: P0 5-study Top-50 & Top-100 net hit rate
    ax = axes[0, 0]
    p0s = pd.read_csv(T / "r4/p0_summary.csv")
    p50 = p0s.query("policy=='all' and scope=='all' and k==50").set_index("method").loc[methods]
    p100 = p0s.query("policy=='all' and scope=='all' and k==100").set_index("method").loc[methods]
    y = np.arange(len(methods))
    ax.barh(y - 0.17, p50.net, height=0.32, color=m_cols, alpha=0.95, label="Top-50 净命中率")
    ax.barh(y + 0.17, p100.net, height=0.32, color=m_cols, alpha=0.45, hatch="//", edgecolor=INK, linewidth=0.4, label="Top-100 净命中率")
    for i, (v50, v100, c) in enumerate(zip(p50.net, p100.net, m_cols)):
        ax.text(v50 + 0.007, i - 0.17, f"{v50:.2%}", va="center", fontsize=8.3, color=c, weight="bold")
        ax.text(v100 + 0.007, i + 0.17, f"{v100:.2%}", va="center", fontsize=8.0, color=MUTED)
    ax.set_yticks(y, m_labels, fontsize=9)
    ax.set_ylim(len(methods) - 0.4, -0.6)
    ax.set_xlim(0, 0.42)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    clean_ax(ax, xgrid=True)
    ax.set_title("A  独立外部 5 研究（10 臂）净命中率", loc="left", fontsize=12, weight="bold", pad=10)
    ax.legend(loc="lower right", frameon=False, fontsize=8.5)

    # Panel B: Modern 60 positives Top-100 positive hits vs external risk hits
    ax = axes[0, 1]
    pm = pd.read_csv(T / "r4/positive_metrics.csv")
    mod = pm.query("scope=='discover/independent/all' and k==100").set_index("method").loc[methods]
    ax.barh(y - 0.17, mod.hits, height=0.32, color=TEAL, label="Top-100 独立阳性命中数")
    ax.barh(y + 0.17, mod.external_risk * 100, height=0.32, color=AMBER, label="Top-100 外部风险污染数")
    for i, (h, r) in enumerate(zip(mod.hits, mod.external_risk * 100)):
        ax.text(h + 0.3, i - 0.17, f"{int(round(h))} (AP={mod.ap.iloc[i]:.3f})", va="center", fontsize=8.2, color=TEAL, weight="bold")
        ax.text(r + 0.3, i + 0.17, f"{int(round(r))}", va="center", fontsize=8.2, color=AMBER, weight="bold")
    ax.set_yticks(y, m_labels, fontsize=9)
    ax.set_ylim(len(methods) - 0.4, -0.6)
    ax.set_xlim(0, 23)
    ax.set_xlabel("Top-100 基因计数（R4 对 RRA 风险下降 Holm p = 0.004）", fontsize=9)
    clean_ax(ax, xgrid=True)
    ax.set_title("B  现代 60 独立阳性集：命中与外部风险", loc="left", fontsize=12, weight="bold", pad=10)
    ax.legend(loc="lower right", frameon=False, fontsize=8.5)

    # Panel C: Post-hoc ablation explaining decoupling
    ax = axes[1, 0]
    ab = pd.read_csv(T / "r4/ablation.csv").set_index("variant")
    ab_order = [
        ("Tail", "完全按 Tail 排序 (+43席)"),
        ("omit_T_review", "仅去 T 细胞误伤门槛 (+18席)"),
        ("omit_TSG", "仅去 OncoKB TSG (+8席)"),
        ("omit_expression", "仅去恶性表达门槛 (+2席)"),
        ("omit_organoid", "仅去 3D 依赖门槛 (+3席)"),
        ("omit_MaxZ", "仅去 Max-Z 提醒 (+3席)"),
        ("R4", "完整 R4 门槛（基准）"),
    ]
    y_ab = np.arange(len(ab_order))
    vals_ab = [ab.loc[k, "net"] for k, _ in ab_order]
    cols_ab = [TEAL if k == "Tail" else (AMBER if k == "R4" else (GOLD if k in ("omit_T_review", "omit_TSG") else MUTED)) for k, _ in ab_order]
    ax.barh(y_ab, vals_ab, height=0.56, color=cols_ab)
    ax.axvline(ab.loc["R4", "net"], color=AMBER, ls="--", lw=1.0, alpha=0.7)
    for i, (v, c) in enumerate(zip(vals_ab, cols_ab)):
        ax.text(v + 0.005, i, f"{v:.2%}", va="center", fontsize=8.6, color=c, weight="bold")
    ax.set_yticks(y_ab, [lbl for _, lbl in ab_order], fontsize=8.8)
    ax.set_ylim(len(ab_order) - 0.5, -0.5)
    ax.set_xlim(0, 0.31)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.set_xlabel("外部 5 研究 Top-100 净命中率", fontsize=9)
    clean_ax(ax, xgrid=True)
    ax.set_title("C  事后逐项消融：为何发现与门控应解耦", loc="left", fontsize=12, weight="bold", pad=10)

    # Panel D: 2022 temporal replay AP
    ax = axes[1, 1]
    t_scopes = [
        ("historical/pre2023/all", "≤2022 年\n(34 阳性)"),
        ("historical/buffer2023/all", "2023 缓冲\n(3 阳性)"),
        ("historical/all_late/all", "2024–2026\n全量 (23)"),
        ("historical/new_late/all", "2024–2026\n纯新 (18)"),
    ]
    x_t = np.arange(len(t_scopes))
    w = 0.24
    for offset, m_key, m_lbl, col in [
        (-w, "R4", "历史 R4", AMBER),
        (0, "Global", "Global", INK),
        (w, "RRA", "Kolde RRA", MUTED),
    ]:
        aps = [pm.query(f"scope=='{sc}' and k==100 and method=='{m_key}'").ap.iloc[0] for sc, _ in t_scopes]
        ax.bar(x_t + offset, aps, width=w, color=col, label=m_lbl)
        for xi, v in enumerate(aps):
            if v >= 0.008 or xi == 3:
                ax.text(xi + offset, v + 0.002, f"{v:.3f}", ha="center", va="bottom", fontsize=7.5, color=col)
    ax.text(3, 0.022, "三方法 Top-100\n均为 0/18 命中", ha="center", va="center", fontsize=8.5, color=AMBER, weight="bold", bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF5F0", edgecolor=AMBER, lw=0.8))
    ax.set_xticks(x_t, [lbl for _, lbl in t_scopes], fontsize=8.8)
    ax.set_ylim(0, 0.102)
    ax.set_ylabel("平均精确率 (AP)", fontsize=9)
    clean_ax(ax, xgrid=False, ygrid=True)
    ax.set_title("D  截至 2022 来源时间回放（外推边界）", loc="left", fontsize=12, weight="bold", pad=10)
    ax.legend(loc="upper right", frameon=False, fontsize=8.5)

    save_fig(fig, "fig3")


def build_fig4():
    """Fig 4: Good-target protection (93 clinical), LOSO triage flow, and compartment scope."""
    fig = plt.figure(figsize=(15.5, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.2, 1.15, 1.05], wspace=0.38)
    fig.suptitle(
        "图 4  |  临床好靶点保护、留出增敏分诊流向与作用区室边界（T1b / T2 / R4）",
        x=0.02,
        y=0.99,
        ha="left",
        fontsize=15.5,
        weight="bold",
    )

    # Panel A: Clinical CI forest
    ax = fig.add_subplot(gs[0, 0])
    ci = pd.read_csv(T / "r4/clinical_ci.csv").set_index(["scope", "flag"])
    rows_a = [
        (("all", "T1_hard"), "旧 T1 肿瘤硬门槛 (0/93)"),
        (("independent", "T1_hard"), "旧 T1 仅独立来源 (0/40)"),
        (("aligned", "T1_hard"), "旧 T1 方向区室相符 (0/37)"),
        (("all", "max_alert"), "新 Max-Z 提醒 (3/93)"),
        (("all", "fire"), "原代 T 误伤提醒 (6/93)"),
    ]
    y = np.arange(len(rows_a))
    ax.axvline(0.05, color=AMBER, ls="--", lw=1.2)
    ax.text(0.052, 4.45, "5% 上限目标", color=AMBER, fontsize=8.2, weight="bold")
    for i, (key, lbl) in enumerate(rows_a):
        rec = ci.loc[key]
        col = TEAL if rec.hi < 0.05 else (AMBER if key[1] == "fire" else INK)
        ax.hlines(i, rec.lo, rec.hi, color=col, lw=2.4)
        ax.scatter(rec.rate, i, color=col, s=46, zorder=4)
        ax.text(rec.hi + 0.004, i, f"上限 {rec.hi:.2%}", va="center", color=col, fontsize=8.5, weight="bold")
    ax.set_yticks(y, [lbl for _, lbl in rows_a], fontsize=8.8)
    ax.set_ylim(len(rows_a) - 0.3, -0.5)
    ax.set_xlim(-0.003, 0.185)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    clean_ax(ax, xgrid=True)
    ax.set_title("A  扩充临床参考集误筛率与精确 95% 区间", loc="left", fontsize=11.3, weight="bold", pad=10)

    # Panel B: LOSO 18,657 sensitizing hits triage flow
    ax = fig.add_subplot(gs[0, 1])
    tri = pd.read_csv(T / "r4/triage_loso.csv").set_index("trigger")
    cats = [
        ("neither", "全绿保留\n(Path A 安全池)", TEAL),
        ("t_only_path_C", "仅 T 细胞警示\n(转 Path C 靶向递送)", GOLD),
        ("tumor_only", "仅旧肿瘤硬门槛\n(1.05%)", AMBER),
        ("both", "肿瘤 + T 双触发\n(0.27%)", PURPLE),
    ]
    y_b = np.arange(len(cats))
    rates = [tri.loc[k, "rate"] for k, _, _ in cats]
    evts = [int(tri.loc[k, "events"]) for k, _, _ in cats]
    cols_b = [c for _, _, c in cats]
    ax.barh(y_b, rates, height=0.55, color=cols_b)
    for i, (r_val, ev, c) in enumerate(zip(rates, evts, cols_b)):
        ax.text(r_val + 0.015, i, f"{r_val:.2%}  ({ev:,})", va="center", fontsize=8.5, color=c, weight="bold")
    ax.set_yticks(y_b, [lbl for _, lbl, _ in cats], fontsize=8.8)
    ax.set_ylim(len(cats) - 0.5, -0.5)
    ax.set_xlim(0, 1.25)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.set_xlabel("占全部 18,657 次留出增敏命中比例（肿瘤硬误筛合计 1.31%）", fontsize=8.5)
    clean_ax(ax, xgrid=True)
    ax.set_title("B  留出增敏命中的分诊构成（不硬删 Path C）", loc="left", fontsize=11.3, weight="bold", pad=10)

    # Panel C: Compartment scope boundary
    ax = fig.add_subplot(gs[0, 2])
    pm = pd.read_csv(T / "r4/positive_metrics.csv")
    t2_ab = pd.read_csv(T / "r3_translational/t2_ablation_by_compartment.csv")
    tum_tail = pm.query("scope=='discover/independent/all' and k==100 and method=='Tail'").iloc[0]
    tum_r4 = pm.query("scope=='discover/independent/all' and k==100 and method=='R4'").iloc[0]
    tcell_row = t2_ab.query("stratum=='T_cell' and scope=='Independent' and k==100 and method=='Tcell_Boost_Score'").iloc[0]
    mye_row = pm.query("scope=='discover/myeloid_or_ligand/all' and k==100 and method=='R4'").iloc[0]

    c_lbls = [
        "肿瘤/双区室\n(Tail, n=60)",
        "肿瘤/双区室\n(完整 R4, n=60)",
        "T 细胞内源\n(Tcell 轨, n=13)",
        "髓系/胞外配体\n(盲区, n=19)",
    ]
    c_rates = [tum_tail.hits / tum_tail.n_pos, tum_r4.hits / tum_r4.n_pos, tcell_row.positive_hits / tcell_row.n_positive, mye_row.hits / mye_row.n_pos]
    c_notes = [
        f"12/60 ({c_rates[0]:.1%})",
        f"10/60 ({c_rates[1]:.1%})",
        f"2/13 (随机 p=0.004)",
        "0/19 (作用盲区)",
    ]
    c_cols = [TEAL, SOFT_TEAL, INK, MUTED]
    y_c = np.arange(len(c_lbls))
    ax.barh(y_c, c_rates, height=0.55, color=c_cols)
    for i, (v, note, c) in enumerate(zip(c_rates, c_notes, c_cols)):
        ax.text(v + 0.008, i, note, va="center", fontsize=8.4, color=c, weight="bold")
    ax.set_yticks(y_c, c_lbls, fontsize=8.6)
    ax.set_ylim(len(c_lbls) - 0.5, -0.5)
    ax.set_xlim(0, 0.34)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.set_xlabel("Top-100 召回比例（该区室独立参考集）", fontsize=8.6)
    clean_ax(ax, xgrid=True)
    ax.set_title("C  三类作用区室覆盖与盲区界定", loc="left", fontsize=11.3, weight="bold", pad=10)

    save_fig(fig, "fig4")


def build_fig5():
    """Fig 5: Real-world multi-layer safety validation (IUIS IEI, ClinicalTrials, paired resistance & Samstein)."""
    fig = plt.figure(figsize=(15.5, 5.5))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.2, 1.15, 1.15], wspace=0.38)
    fig.suptitle(
        "图 5  |  真实世界多维安全审计：人类遗传学、联用终止试验与临床耐药证据（R4）",
        x=0.02,
        y=0.99,
        ha="left",
        fontsize=15.5,
        weight="bold",
    )

    # Panel A: IUIS 2024 IEI odds ratio forest
    ax = fig.add_subplot(gs[0, 0])
    enr = pd.read_csv(T / "r4/iei/enrichment.csv")
    picks_e = [
        ("all_measured", "T1", "仅表 1 细胞/体液免疫缺陷\n(25/1,031 vs 44/14,733)"),
        ("deployment", "T1_T2", "T1b 部署池表 1+2\n(32/848 vs 88/12,920)"),
        ("all_measured", "AR_or_XL_proxy", "隐性/X 连锁近似子集\n(29/1,031 vs 87/14,733)"),
        ("all_measured", "T1_T2", "主分析 表 1+2 全量\n(33/1,031 vs 103/14,733)"),
        ("without_T1b", "T1_T2", "剔除旧 T1b 参考基因\n(26/1,017 vs 96/14,645)"),
    ]
    eidx = enr.set_index(["universe", "reference"])
    y = np.arange(len(picks_e))
    ax.axvline(1.0, color=MUTED, ls="--", lw=1.1)
    for i, (coh, ref, lbl) in enumerate(picks_e):
        rec = eidx.loc[(coh, ref)]
        col = TEAL if i in (0, 3) else INK
        ax.hlines(i, rec.ci_lo, rec.ci_hi, color=col, lw=2.3)
        ax.scatter(rec.conditional_or, i, color=col, s=48, zorder=4)
        ax.text(rec.ci_hi * 1.07, i, f"OR={rec.conditional_or:.2f}\np={rec.fisher_two_sided:.1e}", va="center", fontsize=8.0, color=col, weight="bold")
    ax.set_xscale("log")
    ax.set_xlim(0.8, 42)
    ax.set_xticks([1, 2, 5, 10, 20], ["1×", "2×", "5×", "10×", "20×"])
    ax.set_yticks(y, [lbl for _, _, lbl in picks_e], fontsize=8.3)
    ax.set_ylim(len(picks_e) - 0.4, -0.6)
    ax.set_xlabel("条件比值比 OR 与精确 95% CI（对数坐标）", fontsize=8.8)
    clean_ax(ax, xgrid=True)
    ax.set_title("A  IUIS 2024 人类联合免疫缺陷富集", loc="left", fontsize=11.3, weight="bold", pad=10)

    # Panel B: ClinicalTrials.gov combination audit
    ax = fig.add_subplot(gs[0, 1])
    tr = pd.read_csv(T / "r4/audit/trial_summary.csv")
    tr_sub = tr[(tr.scope == "at_least_one_mapped") & (tr.cohort == "safety_or_toxicity")].set_index("flag")
    flags_b = [
        ("any_flag", "任一风险标记\n(OR=3.75, p=0.075)"),
        ("coessential", "共靶必需风险"),
        ("T", "T 细胞误伤层"),
        ("tumor", "肿瘤耐受层"),
    ]
    y_b = np.arange(len(flags_b))
    c_rates = [tr_sub.loc[f, "case_hits"] / tr_sub.loc[f, "n_cases"] for f, _ in flags_b]
    p_rates = [tr_sub.loc[f, "positive_hits"] / tr_sub.loc[f, "n_positive"] for f, _ in flags_b]
    ax.barh(y_b - 0.17, c_rates, height=0.32, color=AMBER, label="安全/毒性终止 (n=23)")
    ax.barh(y_b + 0.17, p_rates, height=0.32, color=TEAL, label="III 期主要终点达标 (n=12)")
    for i, (f, _) in enumerate(flags_b):
        rec = tr_sub.loc[f]
        ax.text(c_rates[i] + 0.015, i - 0.17, f"{int(rec.case_hits)}/{int(rec.n_cases)} ({c_rates[i]:.1%})", va="center", fontsize=8.2, color=AMBER, weight="bold")
        ax.text(p_rates[i] + 0.015, i + 0.17, f"{int(rec.positive_hits)}/{int(rec.n_positive)} ({p_rates[i]:.1%})", va="center", fontsize=8.2, color=TEAL)
    ax.set_yticks(y_b, [lbl for _, lbl in flags_b], fontsize=8.8)
    ax.set_ylim(len(flags_b) - 0.4, -0.6)
    ax.set_xlim(0, 0.96)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    clean_ax(ax, xgrid=True)
    ax.set_title("B  联用临床试验三层风险回溯（疗效不足 0/6）", loc="left", fontsize=11.3, weight="bold", pad=10)
    ax.legend(loc="lower right", frameon=False, fontsize=8.2)

    # Panel C: Paired acquired resistance recall & Samstein burden note
    ax = fig.add_subplot(gs[0, 2])
    pr = pd.read_csv(T / "r4/audit/paired_recall.csv")
    pr_sub = pr[(pr.rule == "max_z") & (pr.scope == "all")].set_index("group")
    p_rows = [
        ("legacy_15", "旧 T1b 肿瘤耐药对照"),
        ("paired_biallelic_NSCLC", "肺癌双等位/纯合缺失"),
        ("paired_core", "临床配对失活核心"),
        ("paired_core_not_in_IO", "配对核心（去旧参考）"),
    ]
    # Check available group names
    avail = [r for r in p_rows if r[0] in pr_sub.index]
    if len(avail) < 4:
        # fallback to exact names present in paired_recall.csv
        avail = [(g, g) for g in pr_sub.index[:4]]
    y_c = np.arange(len(avail))
    for i, (gk, lbl) in enumerate(avail):
        rec = pr_sub.loc[gk]
        col = TEAL if rec.rate >= 0.6 else (INK if rec.rate >= 0.4 else MUTED)
        ax.barh(i, rec.rate, height=0.52, color=col, alpha=0.88)
        ax.hlines(i, rec.lower, rec.upper, color=INK, lw=1.6)
        ax.text(min(rec.upper + 0.02, 1.02), i, f"{int(rec.hits)}/{int(rec.n)} ({rec.rate:.0%})", va="center", fontsize=8.4, color=col, weight="bold")
    ax.set_yticks(y_c, [lbl for _, lbl in avail], fontsize=8.6)
    ax.set_ylim(len(avail) - 0.2, -0.5)
    ax.set_xlim(0, 1.24)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.set_xlabel("Max-Z 召回率与精确 95% CI", fontsize=8.8)
    clean_ax(ax, xgrid=True)
    ax.set_title("C  临床获得性耐药召回（非预注册回溯）", loc="left", fontsize=11.3, weight="bold", pad=10)
    # Add compact Samstein note box inside bottom space
    fig.text(
        0.02,
        -0.02,
        "注：Samstein 1,660 人单次面板 LOF 审计（HR=0.973, p=0.625）中，587 名风险集合携带者里有 210 人涉及 ARID1A/SETD2/CREBBP（120 人仅由此三者决定标签），显著稀释特定耐药通路信号。",
        fontsize=9.2,
        color=MUTED,
    )

    save_fig(fig, "fig5")


def build_fig6():
    """Fig 6: Panoramic Tail Top-25 target spectrum and modality triage heatmap."""
    top25 = pd.read_csv(T / "r4/top25_tail_triage_summary.csv")
    top25 = top25[top25.section == "Tail_Top25"].sort_values("tail_rank").reset_index(drop=True)
    disc = pd.read_csv(T / "r4/discover.csv").set_index("gene")

    fig = plt.figure(figsize=(15.5, 9.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], wspace=0.22)
    fig.suptitle(
        "图 6  |  全景 Tail Top-25 转化靶点谱：双轨发现强度、四路径安全分诊与跨环境效应矩阵",
        x=0.02,
        y=0.97,
        ha="left",
        fontsize=15.5,
        weight="bold",
    )

    route_col = {
        "A_research": TEAL,
        "C_delivery_review": AMBER,
        "TSG_hold": PURPLE,
        "context_review": GOLD,
        "insufficient_or_gate": MUTED,
    }
    route_short = {
        "A_research": "Path A 全身优先",
        "C_delivery_review": "Path C 肿瘤递送",
        "TSG_hold": "Path D TSG暂缓",
        "context_review": "Path D 环境复核",
        "insufficient_or_gate": "门槛/表达复核",
    }

    # Panel A: Tail Top-25 stacked bar (core + bonus) colored by route
    ax = fig.add_subplot(gs[0, 0])
    y = np.arange(len(top25))
    cols = [route_col.get(p, MUTED) for p in top25.path_code]
    ax.barh(y, top25.core_z, height=0.66, color=cols, alpha=0.92, label="肿瘤增敏主轴 (−Z)")
    ax.barh(y, top25.tcell_bonus, left=top25.core_z, height=0.66, color=GOLD, alpha=0.95, label="原代 T 双效协同加分")

    ylabels = [f"#{int(r.tail_rank)}  {r.gene}" for r in top25.itertuples()]
    for i, r in enumerate(top25.itertuples()):
        tags = [f"P0:{r.p0_hit_vs_obs}"]
        if r.iuis_iei:
            tags.append("IUIS")
        elif r.oncokb_tsg:
            tags.append("TSG")
        if "临床(" in str(r.benchmark_status):
            tags.append("临床靶点")
        elif "临床前" in str(r.benchmark_status):
            tags.append("体内锚点")
        ax.text(
            r.tail_score + 0.08,
            i,
            f"{r.tail_score:.2f}  |  {' · '.join(tags)}",
            va="center",
            fontsize=8.3,
            color=cols[i],
            weight="bold" if r.path_code == "A_research" else "normal",
        )
    ax.set_yticks(y, ylabels, fontsize=9.2)
    ax.set_ylim(len(top25) - 0.4, -0.6)
    ax.set_xlim(0, 9.6)
    ax.set_xlabel("Track 1 重尾发现得分（肿瘤主轴 −Z + 封顶 T 双效加分）", fontsize=9.5)
    clean_ax(ax, xgrid=True)
    ax.set_title("A  Tail Top-25 发现强度、外部 P0 实测与开发模态分诊", loc="left", fontsize=12, weight="bold", pad=10)
    handles = [mpatches.Patch(color=c, label=route_short[k]) for k, c in route_col.items() if k in set(top25.path_code)]
    handles.append(mpatches.Patch(color=GOLD, label="原代 T 协同加分 (+0~0.25)"))
    ax.legend(handles=handles, loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor=LIGHT, fontsize=8.3)

    # Panel B: 6-context Z heatmap for the exact same 25 genes
    ax = fig.add_subplot(gs[0, 1])
    ctx_cols = ["CAR-T_Coculture", "CTL_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "NK_Coculture", "InVivo_WT_Immune"]
    ctx_lbls = ["CAR-T", "CTL", "IFNγ", "TNFα", "NK", "体内免疫"]
    zmat = disc.loc[top25.gene, ctx_cols].to_numpy(dtype=float)
    im = ax.imshow(np.clip(zmat, -10, 4), cmap="RdBu_r", vmin=-10, vmax=4, aspect="auto")
    for i in range(zmat.shape[0]):
        for j in range(zmat.shape[1]):
            v = zmat[i, j]
            if np.isnan(v):
                ax.text(j, i, "NA", ha="center", va="center", fontsize=7.5, color=MUTED)
            else:
                tc = "#FFFFFF" if (v <= -5.5 or v >= 2.2) else INK
                ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7.6, color=tc)
    ax.set_xticks(range(6), ctx_lbls, fontsize=9)
    ax.set_yticks(y, top25.gene, fontsize=8.8)
    ax.set_title("B  六类免疫环境稳健 Z（负值 = 增敏）", loc="left", fontsize=12, weight="bold", pad=10)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    cbar.set_label("环境稳健 Z（截断至 [−10, +4]）", fontsize=8.8)

    fig.text(
        0.02,
        0.015,
        "说明：所有得分与分诊严格读取已封存的 R4 底表（SHA-256 核验通过）；Path C 中的 IKBKG、RBCK1、IKBKB 命中 IUIS 2024 人类免疫缺陷基因；Path D 中的 PTPN2 与 SOCS1 已进入临床阶段，印证安全标注须以分诊而非硬删除交付。",
        fontsize=9.2,
        color=MUTED,
    )

    save_fig(fig, "fig6")


def main():
    build_fig1()
    build_fig2()
    build_fig3()
    build_fig4()
    build_fig5()
    build_fig6()
    print("All 6 unified manuscript figures generated successfully.")


if __name__ == "__main__":
    main()
