r"""诊断 D2：可识别性边界图 —— 哪些环境对比有同研究配对、哪些与单一研究完全共线。

用 QC 元数据判定核心设计等级。图 B 另行标注 Lawson 靶向面板作为外部方向核验。
判定依据是线性模型的“可估计函数”：对比 β_a − β_b 在某个调整模型下可估计，当且仅当
它落在设计矩阵的行空间里。四个调整层级（由宽到严）：
  M0 不调整｜M1 研究固定效应｜M2 研究 + 模型（可加）｜M3 研究×模型 block（只用组内对比）
分类：
  I   同研究同模型直接配对（≥1 个 block 同时含两种环境）
  II  M3 下可估计但没有直接 block（经由其他环境“传递”，依赖一致性假设）
  III 只在 M1/M2 下可估计（依赖研究、模型效应可加的假设）
  IV  任何调整下都不可估计（环境与研究完全共线）——现有公开数据下不可识别

输入：results/tables/module1/m1_screen_qc_audit_102.csv
输出：results/tables/diagnostics/d2_*.csv，results/figures/diagnostics/d2_identifiability_map.png/pdf
运行：python scripts/16_diag_d2_identifiability_map.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from diag_utils import build_arm_table, context_collinearity, contrast_identifiability, study_graph_components
from immune_audit_common import POOL

ROOT = Path(__file__).resolve().parent.parent
QC = ROOT / "results/tables/module1/m1_screen_qc_audit_102.csv"
OUT = ROOT / "results/tables/diagnostics"
FIG = ROOT / "results/figures/diagnostics"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

CTX_ORDER = ["CTL_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "NK_Coculture",
             "InVivo_WT_Immune", "InVivo_ICB", "CAR-T_Coculture"]
SHORT = {"CTL_Coculture": "CTL", "Cytokine_IFNg": "IFN-γ", "Cytokine_TNFa": "TNF-α", "NK_Coculture": "NK",
         "InVivo_WT_Immune": "体内免疫", "InVivo_ICB": "体内ICB", "CAR-T_Coculture": "CAR-T"}
CLS_COLOR = {"I": "#1b7837", "II": "#7fbf7b", "III": "#f1a340", "IV": "#d73027"}

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Noto Sans CJK TC", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def missing_links(arms, pairs):
    """对不可识别（III/IV）的对比，列出“补哪一个实验就能变成 I 类”的最小方案。"""
    rows = []
    for r in pairs[~pairs.identifiability_class.str.startswith(("I_", "II_"))].itertuples():
        a_models = set(arms.loc[arms.context == r.ctx_a, "model"])
        b_models = set(arms.loc[arms.context == r.ctx_b, "model"])
        shared = sorted(a_models & b_models)
        a_studies = arms.loc[arms.context == r.ctx_a].groupby("study")["model"].agg(lambda s: ",".join(sorted(set(s))))
        b_studies = arms.loc[arms.context == r.ctx_b].groupby("study")["model"].agg(lambda s: ",".join(sorted(set(s))))
        rows.append(dict(
            ctx_a=r.ctx_a, ctx_b=r.ctx_b, current_class=r.identifiability_class,
            models_used_in_both_contexts=";".join(shared) or "无",
            option_1=f"在已有 {r.ctx_a} 研究的同一模型上补做 {r.ctx_b}（候选：{'; '.join(f'{s}:{m}' for s, m in a_studies.items())}）",
            option_2=f"在已有 {r.ctx_b} 研究的同一模型上补做 {r.ctx_a}（候选：{'; '.join(f'{s}:{m}' for s, m in b_studies.items())}）",
        ))
    return pd.DataFrame(rows)


def loso_fold_identifiability(arms, contexts):
    """逐个留出研究后，训练设计中还剩哪些可识别对比（路由器的 A1/A2 判定依赖它）。"""
    rows = []
    for s in sorted(arms.study.unique()):
        tr = arms[arms.study != s]
        comp = study_graph_components(tr)
        present = [c for c in contexts if c in set(tr.context)]
        n_pairs = n_ident = 0
        for i, a in enumerate(present):
            for b in present[i + 1:]:
                n_pairs += 1
                n_ident += comp[a] == comp[b]
        rows.append(dict(left_out_study=s, contexts_in_train=len(present), n_pairs=n_pairs,
                         n_pairs_identifiable_study_FE=n_ident,
                         n_pairs_estimable_block_FE=int(contrast_identifiability(tr, present).M3_block_FE_estimable.sum()),
                         components="; ".join("{" + ",".join(SHORT[c] for c in present if comp[c] == k) + "}"
                                              for k in sorted(set(comp[c] for c in present)))))
    return pd.DataFrame(rows)


def plot_map(arms, pairs, coll, path_stem):
    ctxs = [c for c in CTX_ORDER if c in set(arms.context)]
    fig = plt.figure(figsize=(17, 6.2))
    # A：研究 × 环境 关联矩阵（格内数字 = 模型数）
    ax = fig.add_subplot(1, 3, 1)
    inc = arms.groupby(["study", "context"]).model.nunique().unstack().reindex(columns=ctxs).fillna(0)
    inc = inc.loc[sorted(inc.index, key=lambda s: (inc.loc[s].gt(0).sum() == 1, s))]
    ax.imshow(inc.gt(0).to_numpy(), cmap="Greys", vmin=0, vmax=2, aspect="auto")
    for i in range(inc.shape[0]):
        for j in range(inc.shape[1]):
            v = int(inc.iat[i, j])
            if v:
                ax.text(j, i, v, ha="center", va="center", fontsize=7, color="white")
    multi = inc.gt(0).sum(axis=1) >= 2
    ax.set_yticks(range(len(inc)))
    ax.set_yticklabels([("★ " if multi.iloc[i] else "") + s[:28] for i, s in enumerate(inc.index)], fontsize=7)
    ax.set_xticks(range(len(ctxs)))
    ax.set_xticklabels([SHORT[c] for c in ctxs], rotation=45, ha="right", fontsize=8)
    ax.set_title("A 研究 × 环境（数字=模型数；★=多环境研究）", fontsize=10)

    # B：环境网络（边色 = 可识别性类别，线宽 = block FE 下的等效配对数）
    ax = fig.add_subplot(1, 3, 2)
    ang = np.linspace(0, 2 * np.pi, len(ctxs), endpoint=False) + np.pi / 2
    pos = {c: (np.cos(a), np.sin(a)) for c, a in zip(ctxs, ang)}
    for r in pairs.itertuples():
        if r.ctx_a not in pos or r.ctx_b not in pos:
            continue
        cls = r.identifiability_class.split("_")[0]
        (x1, y1), (x2, y2) = pos[r.ctx_a], pos[r.ctx_b]
        if cls == "IV":
            ax.plot([x1, x2], [y1, y2], ls=":", lw=0.8, color=CLS_COLOR["IV"], alpha=0.5)
        else:
            neff = r.M3_block_FE_n_eff_pairs if not np.isnan(r.M3_block_FE_n_eff_pairs) else r.M1_study_FE_n_eff_pairs
            ax.plot([x1, x2], [y1, y2], lw=1 + 1.2 * np.nan_to_num(neff), color=CLS_COLOR[cls])
    nstud = arms.groupby("context").study.nunique()
    for c, (x, y) in pos.items():
        single = coll.set_index("context").loc[c, "R2_on_study"] >= 0.999
        ax.scatter(x, y, s=250 + 120 * nstud[c], color="#d73027" if single else "#4575b4", zorder=3)
        ax.text(x * 1.38, y * 1.35, f"{SHORT[c]}\n({nstud[c]} 项研究)", ha="center", va="center", fontsize=8)
    for k, lab in [("I", "I 直接配对"), ("II", "II 间接"), ("III", "III 需可加假设"), ("IV", "IV 不可识别")]:
        ax.plot([], [], color=CLS_COLOR[k], lw=3 if k != "IV" else 1, ls="-" if k != "IV" else ":", label=lab)
    external_color = "#683bab"
    lawson_edge = ("CTL_Coculture", "InVivo_WT_Immune")
    if all(ctx in pos for ctx in lawson_edge):
        # This overlay is deliberately outside the core graph, estimability tests and matrix.
        start, end = (pos[ctx] for ctx in lawson_edge)
        ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-", connectionstyle="arc3,rad=-0.30",
                                     linestyle=(0, (5, 3)), linewidth=2.3, color=external_color,
                                     shrinkA=9, shrinkB=9, zorder=2.8))
        ax.plot([], [], color=external_color, ls="--", lw=2.3, label="Lawson 外部靶向面板")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=7, frameon=False)
    ax.set_xlim(-1.6, 1.6)
    ax.set_ylim(-1.6, 1.6)
    ax.axis("off")
    ax.set_title("B 环境对比网络（红点=与研究完全共线）", fontsize=10)

    # C：两两对比矩阵
    ax = fig.add_subplot(1, 3, 3)
    n = len(ctxs)
    img = np.full((n, n, 3), 1.0)
    for r in pairs.itertuples():
        if r.ctx_a in ctxs and r.ctx_b in ctxs:
            i, j = ctxs.index(r.ctx_a), ctxs.index(r.ctx_b)
            col = matplotlib.colors.to_rgb(CLS_COLOR[r.identifiability_class.split("_")[0]])
            img[i, j] = img[j, i] = col
            txt = f"{r.direct_blocks}" if r.direct_blocks else ("—" if r.identifiability_class.startswith("IV") else "0")
            ax.text(j, i, txt, ha="center", va="center", fontsize=8)
            ax.text(i, j, txt, ha="center", va="center", fontsize=8)
    ax.imshow(img)
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels([SHORT[c] for c in ctxs], rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels([SHORT[c] for c in ctxs], fontsize=8)
    ax.set_title("C 两两对比（数字=直接配对 block 数）", fontsize=10)
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    if all(ctx in pos for ctx in lawson_edge):
        caption = "B  紫色虚线单列 Lawson EMT6-HA 靶向面板：CTL 与未用 ICB 的体内免疫。A、C 和核心分级仅含全基因组设计。"
        summary_path = ROOT / "results/tables/causal/c2_lawson_emt6_summary.csv"
        if summary_path.is_file():
            summary = pd.read_csv(summary_path).set_index(["discovery", "timepoint"])
            early, late = (summary.loc[("original", tp)] for tp in ("Early", "Late"))
            caption += (f"\n两个读出均与原预测方向吻合的候选数 / 可测候选数：早期 {early.matches_direction}/{early.measured}，"
                        f"晚期 {late.matches_direction}/{late.measured}。")
        fig.text(0.5, 0.034, caption, color=external_color, fontsize=9, ha="center", va="bottom")
    fig.savefig(f"{path_stem}.png", dpi=200)
    fig.savefig(f"{path_stem}.pdf")
    plt.close(fig)


def strict_fold_pairs(arms):
    """Apply 06b's training pool and strict study/model exclusions before testing each contrast."""
    pool = arms[arms.context.isin(POOL)]
    results = []
    for arm in pool.itertuples():
        train = pool[(pool.study != arm.study) & (pool.model != arm.model)]
        if not train.context.eq(arm.context).any():
            continue
        pairs = contrast_identifiability(train)
        results.append(pairs.assign(test_arm=arm.key, test_study=arm.study,
                                    n_train_arms=len(train), n_train_studies=train.study.nunique()))
    return pd.concat(results, ignore_index=True)


def main():
    meta = pd.read_csv(QC)
    for tag, tiers in [("core", ("CORE_GENOMEWIDE",)),
                       ("core_plus_nkdep", ("CORE_GENOMEWIDE", "MECHANISTIC_NKDEP_PANEL"))]:
        arms = build_arm_table(meta, tiers=tiers)
        ctxs = [c for c in CTX_ORDER if c in set(arms.context)] + \
               sorted(set(arms.context) - set(CTX_ORDER))
        pairs = contrast_identifiability(arms, ctxs)
        coll = context_collinearity(arms)
        pairs.to_csv(OUT / f"d2_pairs_{tag}.csv", index=False, encoding="utf-8-sig")
        coll.to_csv(OUT / f"d2_context_collinearity_{tag}.csv", index=False, encoding="utf-8-sig")
        if tag == "core":
            strict_fold_pairs(arms).to_csv(OUT / "d2_strict_fold_pairs.csv", index=False, encoding="utf-8-sig")
            arms.to_csv(OUT / "d2_arm_design_core.csv", index=False, encoding="utf-8-sig")
            missing_links(arms, pairs).to_csv(OUT / "d2_missing_link_options.csv", index=False, encoding="utf-8-sig")
            loso_fold_identifiability(arms, ctxs).to_csv(OUT / "d2_loso_fold_identifiability.csv",
                                                          index=False, encoding="utf-8-sig")
            plot_map(arms, pairs, coll, str(FIG / "d2_identifiability_map"))
        print(f"\n=== {tag}: {len(arms)} 臂 / {arms.study.nunique()} 项研究 / {arms.model.nunique()} 个模型 ===")
        print(pairs.identifiability_class.value_counts().to_string())
        print(coll.to_string(index=False))


if __name__ == "__main__":
    main()
