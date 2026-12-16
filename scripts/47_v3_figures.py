"""Render the six v3 manuscript figures from the parental result tables only."""

from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/tables/v3_clean"
OUT = ROOT / "results/figures/v3_clean"
INK, TEAL, RUST, MUTE, LIGHT = "#19354a", "#007e73", "#b4512c", "#60778c", "#deeaef"
mpl.rcParams.update(
    {
        "font.sans-serif": ["Microsoft YaHei", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "axes.unicode_minus": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": LIGHT,
        "text.color": INK,
        "xtick.color": MUTE,
        "ytick.color": INK,
        "axes.labelcolor": MUTE,
        "font.size": 11,
        "axes.titlecolor": INK,
    }
)


def read(name):
    return pd.read_csv(DATA / (name + ".csv"))


def sheet(n, title, caption, cols=2, height=5.4):
    f = plt.figure(figsize=(12, height))
    f.text(0.045, 1 - 0.37 / height, f"0{n}    {title}", fontsize=17, weight="bold")
    f.text(0.046, 0.17 / height, caption, fontsize=10, color=MUTE)
    gs = f.add_gridspec(
        1,
        cols,
        left=0.115,
        right=0.965,
        bottom=0.92 / height,
        top=1 - 1.23 / height,
        wspace=0.42,
    )
    return f, [f.add_subplot(gs[i]) for i in range(cols)]


def save(f, n):
    for ext in ["pdf", "png"]:
        f.savefig(
            OUT / f"fig{n}.{ext}",
            dpi=190,
            facecolor="white",
            metadata={"CreationDate": None} if ext == "pdf" else None,
        )
    plt.close(f)


def axis(a, title):
    a.set_title(title, loc="left", fontsize=12.5, pad=13, weight="bold")
    a.grid(axis="x", color=LIGHT, lw=0.7)
    a.set_axisbelow(True)
    a.tick_params(length=0, pad=5)


def bars(a, title, labels, vals, fmt=".1f", hues=None):
    axis(a, title)
    n = len(vals)
    a.barh(range(n), vals, color=hues if hues is not None else TEAL, height=0.56)
    a.set_yticks(range(n), labels)
    a.invert_yaxis()
    hi = max(vals)
    a.set_xlim(0, hi * 1.24)
    for i, v in enumerate(vals):
        a.text(v + 0.025 * hi, i, format(v, fmt), va="center", fontsize=10)


def paired(a, title, df, names, fmt=".1f"):
    axis(a, title)
    y = np.arange(len(df))
    hi = df.to_numpy().max()
    a.set_xlim(0, hi * 1.28)
    for j, color in enumerate([MUTE, TEAL]):
        vals = df.iloc[:, j]
        pos = y + (j - 0.5) * 0.35
        a.barh(pos, vals, color=color, height=0.29, label=names[j])
        for i, v in enumerate(vals):
            a.text(v + 0.021 * hi, pos[i], format(v, fmt), va="center", fontsize=9.5)
    a.set_yticks(y, df.index)
    a.invert_yaxis()
    a.legend(
        ncol=2,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.09),
        frameon=False,
        fontsize=9.5,
    )


def design():
    f, (a, b) = sheet(
        1,
        "筛选清洗和共用对照影响环境方差估计",
        "45 臂保留共用 NSG 对照的两组比较，37 臂仅保留其中一组。配对均来自 Lawson 的 RenCa 模型。反向指目标臂 Z ≥ +2。",
    )
    d = read("d1_variance_parental_vs_mixed").set_index("component")
    vals = d.loc["VC_context"] * 100
    bars(
        a,
        "A   环境方差份额（%）",
        ["混合 47 臂", "45 臂原集交集", "45 臂重选", "37 臂六环境"],
        vals.to_list(),
        ".2f",
        [MUTE, TEAL, TEAL, RUST],
    )
    comp = read("parental_vs_mixed_audit")
    pairs = comp[comp.metric.str.startswith("Q1")].set_index("metric")[
        ["mixed_v2", "clean_parental_v3"]
    ]
    pairs.index = ["CTL → IFNγ", "CTL → TNFα"]
    paired(b, "B   来源前 100 名中的反向数", pairs, ["混合版", "仅亲本"], ".0f")
    save(f, 1)


def alarms():
    p0_arms = read("p0_parental_alarm")
    planned = p0_arms.loc[p0_arms.group.eq("alarm"), "planned"].unique().item()
    f, (a, b) = sheet(
        2,
        "历史留出与外部复核的预警覆盖不同",
        f"左图每行是一项研究。右图对研究等权。历史留出沿用原折内评分，P0 使用新主表，涉及 {planned} 个预警基因。",
        height=6.3,
    )
    rates = read("loso_alarm_by_study").sort_values("alarm")
    axis(a, f"A   {len(rates)} 项严格留出研究的反向率（%）")
    y = np.arange(len(rates))
    a.hlines(y, 100 * rates.non_alarm, 100 * rates.alarm, color="#b4cad3")
    for k, c, label in [("non_alarm", MUTE, "未预警"), ("alarm", TEAL, "预警")]:
        a.scatter(100 * rates[k], y, c=c, label=label, s=26, zorder=3)
    a.set_yticks([])
    a.legend(frameon=False, loc="lower right")
    p0 = p0_arms.groupby(["pmid", "group"]).rate.mean().unstack()
    data = pd.DataFrame(
        [rates[["non_alarm", "alarm"]].mean(), p0.mean()], index=["历史留出", "P0 复核"]
    )
    paired(
        b,
        "B   研究等权反向率（%）",
        100 * data[["non_alarm", "alarm"]],
        ["未预警", "预警"],
        ".2f",
    )
    save(f, 2)


def discovery():
    f, (a, b) = sheet(
        3,
        "外部净命中率随可测覆盖与研究构成变化",
        "Top-100 净命中率为增敏数减反向数，再除以可测数或计划名额。右图按可测数计算。",
        height=6,
    )
    d = (
        read("p0_summary")
        .query("k==100")
        .sort_values("net", ascending=False)
        .set_index("method")
    )
    paired(
        a,
        "A   5 研究平均（%）",
        100 * d[["net", "net_planned"]],
        ["可测分母", "计划分母"],
        ".2f",
    )
    st = (
        read("p0_clean_parental_studies")
        .query("k==100")
        .pivot(index="pmid", columns="method", values="net")
    )
    st = st.rename(
        index={
            37732732: "HCT116",
            38091953: "血液瘤 NK",
            38355622: "H929",
            39592459: "CT2A",
            40929270: "MB49",
        }
    )
    paired(
        b,
        "B   各研究净命中率（%）",
        100 * st[["Core", "Global"]].sort_values("Global", ascending=False),
        ["Core", "Global"],
    )
    save(f, 3)


def budget():
    full_eq = read("equal_budget_protection_vs_recall")
    maxz = full_eq.loc[full_eq.gate.str.startswith("干净亲本_MaxZ")].squeeze()
    b_budget = int(maxz.n_flagged_genome)
    df = full_eq.loc[
        full_eq.n_flagged_genome.eq(b_budget)
        & full_eq.gate.str.startswith(("干净亲本_MaxZ", "等预算对照_"))
    ]
    f, (a, b) = sheet(
        4,
        "相同预警名额下的召回与临床参考标记",
        f"每种规则标记 {b_budget:,} / {maxz.n_background:,} 个候选。均匀随机预期召回 {maxz.random_expected_risk10:.3f} 个。临床开发记录不代表患者获益。",
    )
    labs = ["Max-Z", "Global 高端", "环境标准差"]
    bars(
        a,
        "A   独立肿瘤风险召回（共 10 个）",
        labs,
        df.n_risk_recalled.tolist(),
        ".0f",
        [TEAL, MUTE, MUTE],
    )
    p = df[["n_mixed", "n_aligned_ind"]].copy()
    p.index = labs
    paired(b, "B   临床参考标记数", p, ["混合组 93 个", "对齐且独立 17 个"], ".0f")
    save(f, 4)


def reference():
    f, (a, b) = sheet(
        5,
        "已知阳性回收与新增证据的时间回放",
        "左图六种方法的命中均来自旧 R3 参考集。右图为 2022 来源回放，18 个新增收录中有 3 个未见早期检索信号。",
        height=6,
    )
    ref = (
        read("independent_risk_and_positive_audit")
        .query("pool_policy=='all_16432'")
        .set_index("method")
    )
    paired(
        a,
        "A   现代参考集前 100 名的命中数",
        ref[["top100_pos_total", "top100_risk_independent19"]],
        ["独立阳性", "独立风险"],
        ".0f",
    )
    t = (
        read("temporal_replay_null_audit")
        .query("method=='Core'")
        .set_index("n_positives")
    )
    bars(
        b,
        "B   随机前 100 名零命中概率（%）",
        ["新增 18 个", "严格 3 个"],
        (100 * t.loc[[18, 3], "random_prob_zero_hits"]).tolist(),
        ".2f",
        [MUTE, RUST],
    )
    save(f, 5)


def profile():
    f, (a,) = sheet(
        6,
        "仅亲本 Core 前 25 名的环境分数与复核路径",
        "数值为各环境稳健 Z。负值表示增敏，正值表示耐受。灰格为缺测。路径仅指初筛复核方向。",
        cols=1,
        height=10.8,
    )
    a.set_position([0.17, 0.075, 0.59, 0.815])
    top = read("top25_clean_parental_triage")
    cols = [
        "CAR-T_Coculture",
        "CTL_Coculture",
        "Cytokine_IFNg",
        "Cytokine_TNFa",
        "NK_Coculture",
        "InVivo_WT_Immune",
    ]
    z = read("discover_clean_parental").set_index("gene").loc[top.gene, cols].to_numpy()
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "effects", ["#00685e", "#f6f8fa", "#b54822"]
    )
    cmap.set_bad("#ccd6de")
    norm = TwoSlopeNorm(vmin=-15, vcenter=0, vmax=4)
    a.imshow(z, cmap=cmap, norm=norm, aspect="auto")
    a.set_xticks(range(6), ["CAR-T", "CTL", "IFNγ", "TNFα", "NK", "体内免疫"])
    a.xaxis.tick_top()
    a.set_yticks(
        range(len(top)),
        [f"{r.clean_core_rank:02d}   {r.gene}" for r in top.itertuples()],
    )
    a.tick_params(length=0, pad=8)
    labels = {
        "A_research": ("初筛无警报", TEAL),
        "TSG_hold": ("抑癌警示", RUST),
        "C_delivery_review": ("T 细胞预警", RUST),
        "insufficient_or_gate": ("证据或门槛不足", MUTE),
        "IUIS_hold": ("遗传风险", RUST),
        "context_review": ("环境预警", RUST),
    }
    a.text(5.75, -0.8, "复核路径", weight="bold")
    for i, r in enumerate(top.itertuples()):
        name, c = labels[r.path_code]
        a.text(5.75, i, name, va="center", color=c)
        for j, v in enumerate(z[i]):
            a.text(
                j,
                i,
                f"{v:+.1f}" if np.isfinite(v) else "—",
                va="center",
                ha="center",
                color="white" if v < -8 or v > 2.4 else INK,
                fontsize=10,
            )
    save(f, 6)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for draw in (design, alarms, discovery, budget, reference, profile):
        draw()
