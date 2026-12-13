# R2 · DepMap 共依赖能否改善留出研究中的靶点排序？

**严格留出主检验未证实整体排序提升，也未证实真实网络带来增量。** CoEB_Gated 与全局平均的 Top-50 均值差为 −0.013，95% CI [−0.143, +0.082]。在预设的高异质性 Top-500 池内，CoEB 相对全局平均有可见的排序改善。整体结果、高异质性池与网络归因需要分别解读。本轮使用历史 R1 基准的同一批研究，R2 本地协议在本轮真实评估前提交为 `0b726dc`。[冻结协议](R2_预注册.md) · [主终点表](../results/tables/r2_coeb/r2_endpoints.csv)

## 数据与完整性核对

沿用严格留出 38 臂（同时排除研究和同名模型，18 项研究）和仅留研究 38 臂。76 份训练臂名单逐折匹配封存的 06b 名单。四个已有基线的 304 个“臂×方法”结果中，候选范围、Top-50 可测数和六项指标均复现 R1 封存底表。新方法的内层留一研究从所有训练环境移除该研究，再计算全局和目标环境分数，最终测试臂只用于评价。R2 是在已经了解 R1 与 06b 结果后设计的二期方法实验，严格留出支持基准内的比较，新增独立研究仍有验证价值。[逐臂结果](../results/tables/r2_coeb/r2_arms.csv) · [研究级汇总](../results/tables/r2_coeb/r2_study_means.csv)

DepMap 图用 1,361 株细胞系和 16,675 个实际存在于免疫筛选源矩阵的合格基因。传统残差矩阵的索引还包含 299 个仅在 DepMap 出现的合格名称，均无法进入共同可评分池。默认白化阈值下有 20,263 条有向边，12,191 个基因为孤立行（73.1%）。B2M、IFNGR1 没有通过阈值的邻居；PIGS 的前五个邻居为 PIGW、PIGT、PIGV、PIGU、GPAA1。邻居稀疏程度限制了可直接借力的覆盖。白化是预设协方差校正的一种实现；单研究 α 使用训练内一致性，无法独立区分实验条件造成的共同偏移与真实迁移信号。[网络抽查](../results/tables/r2_coeb/r2_graph_qc.csv) · [网络覆盖与边数](../results/tables/r2_coeb/r2_graph_summary.csv) · [输入校验和](../results/tables/r2_coeb/r2_graph_inputs.json)

## E1–E3 · 整体排序与网络归因

严格折先在研究内平均，再对 18 项研究等权。差值为候选方法减对照，越低越好。p 是预设改善方向的单侧 Wilcoxon；区间为研究级配对 bootstrap，5000 次。

| 主对比 | Top-50 ΔZ | 95% CI | 单侧 p |
|---|---:|---:|---:|
| E1 · CoEB_Gated − Global | −0.013 | [−0.143, +0.082] | 0.827 |
| E2 · CoEB − 无网络自适应 | +0.052 | [+0.020, +0.087] | 0.992 |
| E2 · CoEB − 置换图对照 | +0.041 | [+0.009, +0.078] | 0.950 |

三个 Holm 校正 p 均为 1.00。E2 的两个区间方向均偏向对照。只看有至少两项目标训练研究的 16 项测试研究，两项 E2 差值仍为 +0.043 和 +0.041。去掉 MHC-I/IFN 和 GPI 后，E1 为 +0.035（p = 0.894），两项 E2 为 +0.046 和 +0.038；仅去掉 MHC-I/IFN 时结论相同。仅留研究的全量 E1 为 −0.085（95% CI [−0.217, +0.006]，p = 0.098），两项 E2 亦未同时达到判据。图的置换各自重训，主对照为十次预测分数平均后再排名。[去经典轴结果](../results/tables/r2_coeb/r2_non_mhc_sensitivity.csv) · [十次图置换逐次指标](../results/tables/r2_coeb/r2_permutations.csv)

| 方法 | 严格折 Top-50 平均 Z | 命中率 | 反噬率 | AUPRC | U1 | U2 |
|---|---:|---:|---:|---:|---:|---:|
| Global | −1.074 | 23.43% | 3.60% | 0.0563 | 0.1983 | 0.1623 |
| Fixed EB | −1.117 | 22.05% | 3.43% | 0.0574 | 0.1863 | 0.1520 |
| R1 保守路由 | −1.105 | 23.39% | 3.30% | 0.0560 | 0.2009 | 0.1679 |
| Kolde RRA | −0.701 | 21.98% | 8.65% | 0.0602 | 0.1333 | 0.0468 |
| 无网络自适应 | −1.138 | 23.31% | 3.62% | 0.0577 | 0.1969 | 0.1607 |
| 置换图对照 | −1.127 | 23.26% | 3.69% | 0.0576 | 0.1957 | 0.1589 |
| CoEB | −1.086 | 22.78% | 3.91% | 0.0575 | 0.1887 | 0.1496 |
| CoEB_Gated | −1.087 | 22.76% | 3.77% | 0.0569 | 0.1899 | 0.1523 |

## E4–E6 · 收缩权重、排序适用范围与先验敏感性

| 测试环境 | 严格测试臂 | 每折目标训练研究数 | 邻居 α 中位数 | 残余 β 中位数 | CoEB_Gated − Global ΔZ |
|---|---:|---:|---:|---:|---:|
| CAR-T | 8 | 3–5 | 0.383 | 0.348 | +0.144 |
| CTL | 12 | 5–6 | 0.207 | 0.259 | −0.196 |
| IFN-γ | 2 | 1 | 0.258 | 0.129 | +0.050 |
| 体内免疫 | 10 | 1 | 0.287 | 0.143 | +0.016 |
| NK | 6 | 3 | 0.416 | 0.262 | −0.017 |

环境间 ΔZ 为各环境内的研究等权描述，权重按臂取中位数。CAR-T 和 NK 的 α 没有像方案假设的那样趋近零；尤其是 CAR-T，学到的较大权重没有转化为 Top-50 益处。内层在基因组范围优化平方误差，顶端排序仍需要单独评价。[权重逐折记录](../results/tables/r2_coeb/r2_learned_weights.csv) · [分环境研究级指标](../results/tables/r2_coeb/r2_context_summary.csv)

在 06b 定义的训练高异质性 Top-500 池，CoEB 相对 Global 的严格折 Top-50 ΔZ 为 **−0.118**（95% CI [−0.258, −0.025]，名义单侧 p = 0.0216），Spearman 平均差为 **+0.036**（p = 0.0000534），Top-50 反噬率差为 −0.71 个百分点（p = 0.230）。仅留研究的这三个差值为 −0.127、+0.036、−0.81 个百分点。池由训练时的目标环境与其他环境评分差选出，测试只用于计算指标。事后在同一池补做的两项归因对照中，CoEB 的 Top-50 ΔZ 相对无网络自适应为 +0.013（p = 0.749）、相对置换图为 −0.004（p = 0.163）。因此，这个子集的改善说明自适应排序相对 Global 有信号，现有结果不足以把收益归因于 DepMap 的真实邻居关系。[高异质池统计](../results/tables/r2_coeb/r2_top500_summary.csv)

严格折下，完整 3×3 白化网格的 CoEB_Gated − Global ΔZ 落在 −0.040 至 −0.010，均未达到主比较的名义阈值。无白化为 −0.026（p = 0.779），CORUM 为 −0.046（p = 0.248），跨环境权重替代单研究兜底为 −0.020（p = 0.710）。这些设置只用于诊断，默认图按冻结参数报告。[先验敏感性汇总](../results/tables/r2_coeb/r2_prior_sensitivity.csv) · [CORUM 数据来源](https://mips.helmholtz-muenchen.de/corum/download)

## 外部面板

完成 Frangieh、Ramos、Martin 三项研究的 7 个外部面板结果。与 Global 相比，CoEB_Gated 在 3 个 Frangieh 面板改善（ΔZ −0.145 至 −0.163），在 2 个 Martin 与 2 个 Ramos 面板中未改善。两个 Frangieh TIL 汇总部分共享样本。Martin 的训练目标用 QC 标识的未用 ICB 的体内免疫，Ramos 的体内 CAR-T 使用体外 CAR-T 训练后迁移，属于跨条件描述。面板候选库和 Top-k 按来源定义，逐面板解释即可。[外部逐方法结果](../results/tables/r2_coeb/r2_external.csv)

![R2 严格折主对比、训练权重与外部面板](../results/figures/r2_coeb/r2_coeb_benchmark.png)

## 复现

先准备仓库的 DepMap 26Q3、免疫筛选矩阵和 06b/R1 封存底表。CORUM 使用官方接口下载的人类复合物 TXT，HTTP 资源的内容可能更新，按冻结协议核对 SHA-256。两个脚本从仓库根目录运行。图和生成的基因索引缓存在被 Git 忽略的 `data_processed/layer1_crispr/`，基准图形与所有结果表保存在 `results/`。

```powershell
Invoke-WebRequest -Uri 'https://mips.helmholtz-muenchen.de/fastapi-corum/public/file/download_current_file?file_id=human&file_format=txt' -OutFile 'data_raw/reference/corum_human.txt'
Get-FileHash -Algorithm SHA256 'data_raw/reference/corum_human.txt'
python scripts/20a_build_coessential_graph.py
python scripts/20_r2_coessential_eb_benchmark.py
```
