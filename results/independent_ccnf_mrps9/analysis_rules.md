# 看目标结果之前固定的分析规则

2026-12-03，已确认作者公开 CRC-9 计数，尚未提取 CCNF 或 MRPS9 数值。

- 分析单位为原文登记的独立培养。文库中唯一映射到同一基因的引导原始读数求和，非靶向引导单独保留作质控。只比较同一模型、同一终点的处理和匹配对照。公共对照只计一次。T0 和质粒仅用于覆盖核查。
- 第一轮 T 细胞为主分析，第二轮另拟合，避免把同一系列的连续轮次用作新的独立重复。S2 给出同环境同轮次 Ctrl_A vs A、Ctrl_B vs B，故分别为每个环境的 A/B 组设区组；跨环境 A/B 不假定配对。
- 盲于目标，以全库基因应用 edgeR::filterByExpr 的计数要求（min.count=10、min.total.count=15），group 取处理/对照分组。保留后重算文库大小，TMM 归一化。glmQLFit 用默认的新版小计数校正、经验贝叶斯且 robust=TRUE。所有可估计目标沿用这一套模型。若目标未通过过滤，或该比较所有有效引导在所有匹配对照中均小于 10 个原始读数，标为无法可靠判断。
- 两侧单独与相应对照比较。环境效应的零假设为 log2 倍数变化等于零。用 glmQLFTest 的双侧原始 p，在预设方向正确时直接取该数，方向相反或为零时记为 1。联合 p 取两边较大值，对两个基因作 Holm 校正。无法检验的条目保留空值，并占一个校正名额。
- 区间优先用固定该基因的经验贝叶斯准离散度和对应自由度、对负二项模型中该对比的零假设值求解的 95% 剖面准似然区间。每次给出由模型估计的处理减对照效应。IFN 和 TNF 观察时间相近，可在联合模型中估计两种环境的效应差及区间。T 细胞 72 小时后另行扩增，其观察时间和 TNF 不相称，仅比较各侧方向。
- 验证 IFNGR1/2、JAK1/2 在 IFN 侧以及 TNFRSF1A 在 TNF 侧方向与作者一致，查看非靶向引导变化的分布和中心。逐引导和逐培养的 TMM 归一化描述性 log2 变化使用每样本 0.5 的等效文库大小计数修正，另保留目标原始读数。不把引导当作独立培养。

## 补充记录（仍盲于目标，2026-12-03）

附表 S1 中两个 IFN 对照的总计数，与 S7 按列名求和得到的 A、B 总数恰好互换。四组处理和同期对照的类别清楚。除以 S7 原列名和 S2 逐重复列名配对的主模型外，预先加入两项敏感性分析：只交换 IFN 对照 A/B 的配对，以及 IFN 两组间完全不配对。其他环境沿用原样本配对，每项均重拟合全库模型。
## 软件与重跑

本目录中运行 `Rscript analyze.R`，Windows 此次使用 `D:/tool/context-causal-R/app/bin/Rscript.exe`。输入为 `samples.csv`、`inputs/guide_counts.tsv.gz`、`inputs/guide_mapping.csv` 和 `author_crosscheck.csv`（`python prepare.py all` 或分步运行 authors 后生成）。R 4.6.2，Bioconductor 3.24 的 edgeR 5.0.0、limma 4.0.0，CRAN statmod 1.5.2；新环境可用 R 的 `install.packages("BiocManager")`、`BiocManager::install("edgeR", version="3.24")` 安装相应框架。实际用到的版本见 `model_run.txt`。以下分别列出已用的 Windows 二进制包。[edgeR](https://bioconductor.org/packages/3.24/bioc/bin/windows/contrib/4.6/edgeR_5.0.0.zip) · [limma](https://bioconductor.org/packages/3.24/bioc/bin/windows/contrib/4.6/limma_4.0.0.zip) · [statmod](https://cloud.r-project.org/bin/windows/contrib/4.6/statmod_1.5.2.zip)

95% 区间的计算固定全库估计的离散度和各基因经收缩的准离散度，对设定的单一对比值重新优化模型中的其余系数，在 F(1, 经调整自由度) 临界值处取上下限。代码在实际每一个对比、每一个提取的基因上检查零效应的 F 统计量是否与 edgeR 相符。区间是各侧的点态区间。联合检验使用上述保守 p 值规则。引导层面的趋势与培养趋势均是描述性读数。

结果表的 `both_guides_same_sign` 比较每条引导跨两次培养的平均 log2 变化与模型方向；`both_cultures_same_sign` 比较每次培养内合并两条引导后的方向；`all_guide_culture_signs_agree` 则要求逐引导、逐培养四个读数都同向。第一次查看两个基因后补加最后一列，方便看出 MRPS9 在不同培养间的引导分歧，原定检验与结论未变。
