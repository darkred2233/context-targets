"""Render the four distinct endpoints from the checked R4 tables."""

from importlib import import_module
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

d = import_module("38_r4_diagnostics")
d.r.verify()
read = d.read
dest = d.r.ROOT / "results/figures/r4"
dest.mkdir(exist_ok=True, parents=True)
ink = "#142D47"
teal = "#00786D"
muted = "#526980"
amber = "#BE5927"
mpl.rcParams.update(
    {
        "font.sans-serif": ["Microsoft YaHei", "Noto Sans CJK SC", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.spines.right": False,
        "axes.spines.bottom": False,
        "axes.unicode_minus": False,
        "font.size": 11,
        "text.color": ink,
        "xtick.color": muted,
        "ytick.color": ink,
    }
)
fig, axes = plt.subplots(2, 2, figsize=(13, 8.3))
fig.subplots_adjust(
    left=0.14, right=0.965, bottom=0.135, top=0.80, wspace=0.46, hspace=0.60
)
fig.text(0.04, 0.922, "R4  |  正向发现与安全分诊", fontsize=23, weight="bold")
fig.text(
    0.04,
    0.867,
    "重尾分数保留了外部增敏信号。完整门槛缩小了候选范围，未改善外部净命中率。",
    fontsize=14,
    color=muted,
)


def style(ax, title, labels, limit, ticks):
    ax.set_title(title, loc="left", fontsize=13, pad=12, weight="bold")
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#E3EBF0")
    ax.tick_params(length=0, pad=7)
    ax.set_yticks(np.arange(len(labels)), labels)
    ax.set_ylim(len(labels) - 0.5, -0.5)
    ax.set_xlim(0, limit)
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))


def bars(ax, vals, colors):
    for i, (val, c) in enumerate(zip(vals, colors)):
        ax.barh(i, val, color=c, height=0.58)
        ax.text(
            val + 0.015 * ax.get_xlim()[1],
            i,
            f"{val:.2%}",
            va="center",
            color=c,
            weight="bold",
            fontsize=10,
        )


o = ["Global", "Tail", "Core", "RRA", "R4", "T2"]
colors = [ink, teal, muted, muted, amber, muted]
ax = axes[0, 0]
a = (
    read("p0_summary")
    .query("scope=='all' and policy=='all' and k==100")
    .set_index("method")
    .loc[o]
)
style(ax, "A    外部 Top-100  |  增敏率减耐受率", o, 0.31, [0, 0.1, 0.2, 0.3])
bars(ax, a.net, colors)
ax = axes[0, 1]
b = (
    read("positive_metrics")
    .query("scope=='discover/independent/all' and k==100")
    .set_index("method")
    .loc[o]
)
style(ax, "B    现代阳性集  |  平均精确率 AP", o, 0.113, [0, 0.03, 0.06, 0.09])
bars(ax, b.ap, colors)
ax = axes[1, 0]
c = (
    read("clinical_ci")
    .set_index(["scope", "flag"])
    .loc[
        [
            ("all", "T1_hard"),
            ("independent", "T1_hard"),
            ("aligned", "T1_hard"),
            ("all", "max_alert"),
        ]
    ]
)
style(
    ax,
    "C    临床参考  |  比例与精确 95% 区间",
    ["旧门槛  0/93", "独立组  0/40", "方向相符  0/37", "Max-Z  3/93"],
    0.125,
    [0, 0.05, 0.10],
)
ax.axvline(0.05, color=amber, ls="--", lw=1.2)
for i, a in enumerate(c.itertuples()):
    col = teal if a.hi < 0.05 else ink
    ax.hlines(i, a.lo, a.hi, color=col, lw=2.3)
    ax.scatter(a.rate, i, color=col, s=45, clip_on=False)
    ax.text(
        max(a.hi + 0.003, 0.053), i, f"{a.hi:.2%}", va="center", color=col, fontsize=10
    )
ax = axes[1, 1]
e = read("iei/enrichment").iloc[0]
style(
    ax,
    "D    两组中 IUIS 联合免疫缺陷基因占比",
    ["T 细胞预警组", "未触发组"],
    0.042,
    [0, 0.01, 0.02, 0.03, 0.04],
)
bars(ax, [e.flag_rate, e.nonflag_rate], [teal, muted])
fig.text(
    0.04,
    0.059,
    "A 按 5 项研究等权，10 个臂内缺测不递补。B 收录 60 个可测阳性，背景共 16,432 个基因。C 虚线为 5% 上限目标。",
    fontsize=10,
    color=muted,
)
fig.text(
    0.04,
    0.026,
    "D 为人类遗传病目录富集，不能用于估计患者不良反应概率。Core 为肿瘤主轴，Tail 加入封顶协同分，R4 再应用分诊门槛。",
    fontsize=10,
    color=muted,
)
for ext in ("png", "pdf"):
    fig.savefig(dest / ("r4." + ext), dpi=175)
plt.close(fig)
