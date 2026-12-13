"""Regenerate the P0/P1 comparison figure and leave-one-study-out diagnostic."""

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

root = Path(__file__).resolve().parents[1] / "results"
data = root / "tables/p0_p1"
out = root / "figures/p0_p1"
out.mkdir(exist_ok=True, parents=True)
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": [
            "Microsoft YaHei",
            "Noto Sans CJK SC",
            "SimHei",
            "DejaVu Sans",
        ],
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
    }
)
navy, grey, bold, red, blue = "#132e43", "#50697a", "#144965", "#c04d32", "#117b78"


def label(x, y, s, size=12, c=navy, weight="normal"):
    fig.text(x, y, s, fontsize=size, color=c, weight=weight)


def axis(pos, title, lim, ticks):
    ax = fig.add_axes(pos)
    ax.set_title(title, loc="left", fontsize=13, color=bold, weight="bold", pad=20)
    ax.spines[:].set_visible(False)
    ax.set_xlim(0, lim)
    ax.set_xticks(ticks)
    ax.tick_params(axis="both", length=0, pad=8, labelsize=10, labelcolor=grey)
    ax.grid(axis="x", color="#e0e8e9", linewidth=0.8)
    ax.set_axisbelow(True)
    return ax


if __name__ == "__main__":
    history = pd.read_csv(data.parent / "router/r1_h3_axis_sensitivity.csv").iloc[0]
    ext = (
        pd.read_csv(data / "p0_external_results.csv").set_index("scope").loc["primary"]
    )
    studies = (
        pd.read_csv(data / "p0_external_studies.csv")
        .query("scope=='primary'")
        .set_index("pmid")
    )
    studies["delta_without"] = (studies.delta.sum() - studies.delta) / (
        len(studies) - 1
    )
    studies.to_csv(data / "p0_posthoc_leave_one_out.csv")
    fig = plt.figure(figsize=(14, 7.6), facecolor="white")
    label(0.038, 0.917, "反向耐受预警在独立研究中的表现", 22, navy, "bold")
    label(
        0.039,
        0.862,
        "研究等权率差从历史留出的 %+.2f 降至外部验证的 %+.2f 个百分点。外部 5 项研究中，2 项为正，2 项为负，1 项为零。"
        % (100 * history.rate_difference, 100 * ext.delta),
        12,
        grey,
    )
    a = axis(
        [0.151, 0.218, 0.318, 0.527],
        "A    预警组和未预警组的反向耐受率（%）",
        21,
        [0, 5, 10, 15, 20],
    )
    labels = [
        "历史留出 · 18 项",
        "外部验证 · 5 项",
        "HCT116 · CTL",
        "血液瘤 · NK（5 臂）",
        "H929 · NK 联合抗体",
        "CT2A · CTL 与 NK",
        "MB49 · 体内 ICB",
    ]
    pairs = [
        (history.rate_left, history.rate_right),
        (ext.alarm_rate, ext.other_rate),
        *studies[["alarm_rate", "other_rate"]].to_numpy(),
    ]
    ys = [7, 6, 4.65, 3.6, 2.55, 1.5, 0.45]
    a.set_ylim(-0.05, 7.65)
    a.axhspan(5.53, 7.64, color="#f1f6f7", zorder=-1)
    a.set_yticks(ys, labels)
    for i, ((alarm, other), y) in enumerate(zip(pairs, ys)):
        x, z = alarm * 100, other * 100
        a.plot([x, z], [y, y], c="#b3c4ce", lw=2.3)
        a.scatter(
            [z],
            [y],
            s=86,
            c=blue,
            marker="s",
            zorder=3,
            clip_on=False,
            label="未预警" if i == 0 else None,
        )
        a.scatter(
            [x],
            [y],
            s=44,
            c=red,
            marker="o",
            zorder=4,
            clip_on=False,
            label="预警" if i == 0 else None,
        )
        if i < 2:
            a.text(x + 0.55, y + 0.12, f"{x:.2f}", color=red, fontsize=10)
            a.text(z - 0.45, y - 0.26, f"{z:.2f}", color=blue, fontsize=10, ha="right")
    a.legend(
        loc="upper left",
        bbox_to_anchor=(-0.05, -0.091),
        frameon=False,
        ncol=2,
        fontsize=10,
    )
    b = axis(
        [0.635, 0.218, 0.325, 0.527],
        "B    等预算复核触及的事件数（合计）",
        70,
        [0, 20, 40, 60],
    )
    b.set_ylim(-0.8, 6.6)
    b.axhspan(-0.8, 1.93, color="#f1f6f7", zorder=-1)
    internal = (
        pd.read_csv(data / "p1_summary.csv")
        .query("scope=='strict'")
        .set_index("method")
    )
    external = (
        pd.read_csv(data / "p0_external_budget.csv")
        .query("scope=='all'")
        .set_index("method")
    )
    y2 = [6, 4.83, 3.66, 2.49, 1.01, -0.16]
    b.set_yticks(
        y2,
        [
            "R1 与最高分",
            "目标环境分数",
            "跨环境标准差",
            "目标与全局差值",
            "R1 与最高分",
            "跨环境标准差",
        ],
    )
    for i, (y, m) in enumerate(zip(y2, ["R1", "target", "sd", "gap", "R1", "sd"])):
        r = (internal if i < 4 else external).loc[m]
        for dy, col, val, name in [
            (0.18, red, r.bad, "反向耐受"),
            (-0.18, blue, r.hit, "真实增敏"),
        ]:
            b.barh(y + dy, val, height=0.275, color=col, label=name if i == 0 else None)
            b.text(
                val + 1.1,
                y + dy,
                f"{val:.0f}",
                ha="left",
                va="center",
                fontsize=10,
                color=col,
            )
    b.text(
        69, 5, "历史留出\n263 个名额", ha="right", va="center", fontsize=9, color=grey
    )
    b.text(
        69, 0.48, "外部验证\n53 个名额", ha="right", va="center", fontsize=9, color=grey
    )
    b.legend(
        loc="upper left",
        bbox_to_anchor=(-0.05, -0.091),
        frameon=False,
        ncol=2,
        fontsize=10,
    )
    label(
        0.039,
        0.041,
        "A 先在研究内平均，再在研究间等权。B 每种方法使用相同复核名额，按基因与臂的组合计数。预警只提示复核，真实增敏计数反映直接剔除的潜在代价。",
        10,
        grey,
    )
    for ext in ["pdf", "png"]:
        fig.savefig(out / f"p0_p1.{ext}", dpi=175)
