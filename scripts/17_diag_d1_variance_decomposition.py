r"""诊断 D1：筛选分数的方差分解 —— 免疫环境、研究批次、癌种/细胞模型各解释多少？

响应变量：每个“环境 × 研究 × 模型”臂的基因 Z（与 06b 相同：筛选均值 → 稳健 z → 去 2D 内源依赖）。
模型：Z_ga = μ_g + u_环境 + u_研究 + u_模型 + ε（交叉随机截距；μ_g 为基因自身截距）。
  - 基因集合并 REML：同一基因集内的基因共享方差结构，只需 47×47 的叉积矩阵，几秒算完；
  - 共性分析：7 个 Venn 分量，“环境∩研究”= 现有设计下无法在环境与批次间归属的份额；
  - 不确定性：逐个留出研究的刀切法（jackknife）；
  - 敏感性：①加入癌种层级（模型嵌套于癌种）②只用可识别子集（多环境 block）③逐个去掉一种环境；
  - 单基因 REML（活跃基因）：只做描述和路由器的备选门控，不单独下结论（单基因估计噪声大）。

输入：与 06b 相同（data_processed/layer1_crispr/immune_screens_zscore_matrix.parquet 等）
输出：results/tables/diagnostics/d1_*.csv，results/figures/diagnostics/d1_variance_partition.png
运行：python scripts/17_diag_d1_variance_decomposition.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from diag_utils import CANCER_TYPE, incidence, pooled_S, reml_vc, variance_partition
from immune_audit_common import legacy, load_data, z
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results/tables/diagnostics"
FIG = ROOT / "results/figures/diagnostics"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
FLIPS = ROOT / "results/tables/december_audit/m1_flip_genes.csv"
GPI = ROOT / "results/tables/december_audit/m1_gpi.csv"
MHC_IFN = ["B2M", "TAP1", "TAP2", "TAPBP", "IFNGR1", "IFNGR2", "JAK1", "JAK2", "STAT1", "NLRC5",
           "IRF1", "PSMB8", "PSMB9", "ERAP1"]
FACTORS = ["context", "study", "model"]
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Noto Sans CJK TC", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def build_arm_matrix(tiers=("CORE_GENOMEWIDE",), baseline=False):
    """与 06b bench() 完全相同的臂构建，保证方差分解和 LOSO 用的是同一份分数。"""
    wide, meta, med, dm = load_data(baseline)
    core = meta[meta.qc_tier.isin(tiers)]
    cols, arms = {}, []
    for (context, st, m), g in core.groupby(["refined_context", "study_id", "model_key"]):
        key = f"{context}__{st}__{m}"
        v = z(wide[g.screen_id].mean(axis=1))
        cols[key] = legacy.resid_intrinsic(v, dm)[0]
        arms.append(dict(key=key, context=context, study=st, model=m, species=g.species.iloc[0],
                         n_screens=len(g)))
    am = pd.DataFrame(arms)
    am["block"] = am.study + "|" + am.model
    am["cancer"] = am.model.map(CANCER_TYPE).fillna("Unknown")
    return pd.DataFrame(cols)[am.key], am, med


def gene_sets(mat, med):
    elig = med[med > -0.6].index.intersection(mat.index)
    complete = mat.loc[elig].dropna().index
    active = complete[(mat.loc[complete].abs() >= 2.5).sum(axis=1) >= 2]
    flips = pd.read_csv(FLIPS)["gene"]
    gpi = pd.read_csv(GPI)["gene"].unique()
    sets = {
        "all_eligible_complete": complete,
        "active_|z|>=2.5_in_2arms": active,
        "M1_flip_candidates": complete.intersection(flips),
        "active_non_flip": active.difference(flips),
        "MHC_I_IFN_14": complete.intersection(MHC_IFN),
        "GPI_axis": complete.intersection(gpi),
    }
    coverage = pd.DataFrame([
        dict(gene_set=k, n_complete=len(v), analyzed=len(v) >= 5) for k, v in sets.items()
    ])
    coverage.to_csv(OUT / "d1_gene_set_coverage.csv", index=False)
    print(f"[D1] DepMap eligible genes in screen matrix: {len(elig)}", flush=True)
    return {k: v for k, v in sets.items() if len(v) >= 5}, complete


def partition(Y, am, factors=FACTORS):
    return variance_partition(Y, {f: am[f].to_numpy() for f in factors})


def jackknife(mat, am, genes, comps=("VC_context", "VC_study", "VC_model", "VC_residual",
                                      "CA_context", "CA_context∩study")):
    """逐个留出研究，重算份额，返回刀切标准误。"""
    studies = sorted(am.study.unique())
    vals = []
    for s in studies:
        sub = am[am.study != s]
        g = mat.loc[genes, sub.key].dropna().index
        vp = partition(mat.loc[g, sub.key].to_numpy(), sub).set_index("component")["share"]
        vals.append(vp.reindex(list(comps)).to_numpy())
    vals = np.array(vals)
    n = len(studies)
    se = np.sqrt((n - 1) / n * ((vals - vals.mean(0)) ** 2).sum(0))
    return pd.Series(se, index=list(comps)), pd.DataFrame(vals, index=studies, columns=list(comps))


def per_gene(mat, am, genes):
    rows = []
    K = {f: incidence(am[f]) for f in FACTORS}
    for g in genes:
        y = mat.loc[g, am.key].to_numpy(float)
        ok = ~np.isnan(y)
        if ok.sum() < 20:
            continue
        S = np.outer(y[ok], y[ok])
        fit = reml_vc(S, 1, [K[f][np.ix_(ok, ok)] for f in FACTORS], n_starts=3)
        tot = fit["sigma2"].sum() + fit["sigma2_e"]
        rows.append(dict(gene=g, n_arms=int(ok.sum()),
                         **{f"share_{f}": v / tot for f, v in zip(FACTORS, fit["sigma2"])},
                         share_residual=fit["sigma2_e"] / tot))
    df = pd.DataFrame(rows)
    shares = df[[f"share_{f}" for f in FACTORS] + ["share_residual"]]
    df["dominant_source"] = shares.idxmax(axis=1).str.replace("share_", "")
    return df


def plot(tab, path):
    sets = tab.gene_set.unique()
    comps = ["CA_context", "CA_study", "CA_model", "CA_context∩study", "CA_context∩model",
             "CA_study∩model", "CA_context∩study∩model", "CA_unexplained"]
    lab = ["环境独有", "研究独有", "模型独有", "环境∩研究", "环境∩模型", "研究∩模型", "三者共享", "未解释"]
    names = {"all_eligible_complete": "全部完整", "active_|z|>=2.5_in_2arms": "活跃",
             "M1_flip_candidates": "反转候选", "active_non_flip": "活跃非反转",
             "MHC_I_IFN_14": "MHC-I/IFN", "GPI_axis": "GPI"}
    shares = tab.pivot(index="gene_set", columns="component", values="share").loc[sets]
    counts = tab.groupby("gene_set").n_genes.first()
    labels = [f"{names[s]} (n={counts[s]:,})" for s in sets]
    fig, (bars, heat) = plt.subplots(1, 2, figsize=(14, 4.8), layout="constrained",
                                    gridspec_kw={"width_ratios": [1, 1.6]})
    left = np.zeros(len(sets))
    for factor, label, color in zip(["context", "study", "model", "residual"],
                                    ["环境", "研究", "模型", "残差"],
                                    ["#197868", "#c87332", "#61689b", "#d7d9dc"]):
        values = shares[f"VC_{factor}"].to_numpy() * 100
        bars.barh(range(len(sets)), values, left=left, label=label, color=color)
        left += values
    bars.set_yticks(range(len(sets)), labels)
    bars.invert_yaxis()
    bars.set_xlim(0, 100)
    bars.set_xlabel("完整模型的方差份额 (%)")
    bars.set_title("D   交叉随机效应 REML")
    bars.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4, frameon=False)
    values = shares[comps].to_numpy() * 100
    limit = max(abs(values.min()), abs(values.max()))
    heat.imshow(values, aspect="auto", cmap="RdBu_r", vmin=-limit, vmax=limit)
    heat.set_yticks(range(len(sets)), [names[s] for s in sets])
    heat.set_xticks(range(len(lab)), lab, rotation=35, ha="right")
    for (i, j), val in np.ndenumerate(values):
        heat.text(j, i, f"{val:.1f}", ha="center", va="center",
                  color="white" if abs(val) > 0.65 * limit else "#202020")
    heat.set_title("E   子模型残差变化的共性分量 (%)")
    fig.savefig(path.with_suffix(".png"), dpi=200)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)


def main():
    mat, am, med = build_arm_matrix()
    sets, complete = gene_sets(mat, med)
    print(f"[D1] {len(am)} 臂 / {am.study.nunique()} 研究 / {am.model.nunique()} 模型；完整基因 {len(complete)}")

    # A. 主分析：各基因集的三因素方差分解与共性分析
    rows = []
    for name, genes in sets.items():
        vp = partition(mat.loc[genes, am.key].to_numpy(), am)
        vp.insert(0, "gene_set", name)
        vp.insert(1, "n_genes", len(genes))
        rows.append(vp)
    main_tab = pd.concat(rows, ignore_index=True)

    # B. 不确定性：刀切法（主基因集）
    se, jk = jackknife(mat, am, sets["active_|z|>=2.5_in_2arms"])
    jk.index.name = "left_out_study"
    jk.to_csv(OUT / "d1_jackknife_by_left_out_study.csv", encoding="utf-8-sig")
    main_tab = main_tab.merge(se.rename("jackknife_se_active").rename_axis("component").reset_index(),
                              on="component", how="left")
    main_tab.loc[main_tab.gene_set != "active_|z|>=2.5_in_2arms", "jackknife_se_active"] = np.nan
    main_tab.to_csv(OUT / "d1_variance_partition.csv", index=False, encoding="utf-8-sig")
    plot(main_tab, FIG / "d1_variance_partition")

    # C. 敏感性：癌种层级（模型嵌套于癌种）—— 只报方差分量
    sens = []
    act = sets["active_|z|>=2.5_in_2arms"]
    S, G = pooled_S(mat.loc[act, am.key].to_numpy())
    for label, fs in [("context+study+model", FACTORS),
                      ("context+study+cancer+model", ["context", "study", "cancer", "model"]),
                      ("context+study+species+model", ["context", "study", "species", "model"])]:
        fit = reml_vc(S, G, [incidence(am[f]) for f in fs])
        tot = fit["sigma2"].sum() + fit["sigma2_e"]
        sens += [dict(analysis=label, component=f, share=v / tot) for f, v in zip(fs, fit["sigma2"])]
        sens.append(dict(analysis=label, component="residual", share=fit["sigma2_e"] / tot))

    # D. 敏感性：只用可识别子集（同一 block 内有 ≥2 种环境）
    nb = am.groupby("block").context.nunique()
    sub = am[am.block.isin(nb[nb >= 2].index)]
    g_sub = mat.loc[act, sub.key].dropna().index
    S2, G2 = pooled_S(mat.loc[g_sub, sub.key].to_numpy())
    fit = reml_vc(S2, G2, [incidence(sub.context), incidence(sub.block)])
    tot = fit["sigma2"].sum() + fit["sigma2_e"]
    lab = f"identifiable_subset({len(sub)}臂/{sub.study.nunique()}研究): context+block"
    sens += [dict(analysis=lab, component=f, share=v / tot) for f, v in zip(["context", "block"], fit["sigma2"])]
    sens.append(dict(analysis=lab, component="residual", share=fit["sigma2_e"] / tot))

    # E. 敏感性：逐个去掉一种环境（看环境方差由谁贡献，尤其是与研究完全共线的 CAR-T）
    for c in sorted(am.context.unique()):
        s3 = am[am.context != c]
        g3 = mat.loc[act, s3.key].dropna().index
        vp = partition(mat.loc[g3, s3.key].to_numpy(), s3).set_index("component")["share"]
        for comp in ["VC_context", "VC_study", "VC_model", "CA_context", "CA_context∩study"]:
            sens.append(dict(analysis=f"drop_{c}", component=comp, share=vp.get(comp, np.nan)))
    pd.DataFrame(sens).to_csv(OUT / "d1_sensitivity.csv", index=False, encoding="utf-8-sig")

    # F. 单基因（活跃基因）：描述 + 路由器备选门控
    pg = per_gene(mat, am, act)
    flips = set(sets.get("M1_flip_candidates", []))
    pg["is_M1_flip"] = pg.gene.isin(flips)
    pg.to_csv(OUT / "d1_gene_level_vc.csv", index=False, encoding="utf-8-sig")

    print(main_tab[main_tab.component.str.startswith(("VC_", "CA_"))]
          .pivot(index="component", columns="gene_set", values="share").round(3).to_string())
    print(pd.DataFrame(sens).head(12).round(3).to_string(index=False))
    print(pg.groupby("is_M1_flip")[[c for c in pg.columns if c.startswith("share_")]].median().round(3))


if __name__ == "__main__":
    with threadpool_limits(limits=1, user_api="blas"):
        main()
