# R3 T3B · 外部锁盒盲态准入核查

2026-12-11。现有证据支持 **1 项满足来源与设计准入、1 项待补证**。锁盒继续封存。研究数仍低于计划的下限。此次核查使用论文方法、数据声明、公开文件清单、样本标签、表结构、覆盖量和 SHA-256。尚未按基因读取效应方向或排序，亦未将候选文件与 T1b/T2 分数相连。

## 可用与待补证的比较

- **Liu 等，2025，MB49 体内抗 PD-1 对 PBS。** GEO 登记两批独立子文库。A 每组 2 个肿瘤，B 每组 4 个肿瘤。原论文报道靶向 2,013 个基因。公开的抗 PD-1、PBS 和质粒/细胞池三张表共有 21,403 个相同 sgRNA 标签，其中 19,914 条具有靶基因标签，对应 2,007 个不同基因符号。两张终点表为按条件汇总的无表头计数；GEO 同时提供逐样本的原始测序登录记录。核查时将两个子文库视为同一项研究的同一生物学对比，独立重复与混合文库的合并方式留待 T3 冻结。仓库的历史文档、筛选元数据、参考集均未检出此 GEO、文章或模型作为训练输入。 [论文](https://pubmed.ncbi.nlm.nih.gov/40929270/) · [GEO GSE235588](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235588)
- **Vasan 等，2026，KP 肺腺癌抗 PD-1 对 IgG。** 官方表的 `Primary Screen Gene Score` 含 1,370 个唯一基因符号，均能连接同一文件的文库标签。作者方法定义 `Differential Gene Score` 为抗 PD-1 与 IgG 基因分数之差。作者另报告约 2,900 个文库靶向基因，公开材料未交代为何主筛选工作表仅有 1,370 个，以及缺失是否与效应方向相关。每 5 个肿瘤合并一份样本，公开文件提供汇总分数。该比较在覆盖形成机制澄清前列为待补证。小型验证子文库因按初筛结果选择且只有 51 个数据行而排除。 [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13104462/) · [官方补表](https://pmc-oa-opendata.s3.amazonaws.com/PMC13104462.1/40170_2026_426_MOESM1_ESM.xlsx)

可用及待补证文件已按原始字节保存在 `data_raw/crispr_lockbox_r3/`。清单中的 URL 与 SHA-256 按 `|` 分隔，顺序一一对应。小鼠基因到人类同源基因的实测可用覆盖尚须在冻结的统一清洗流程中核对，现有覆盖数均以源数据标签计。

## 原候选五项

| 候选 | 数据与设计核查 | 判定 |
|---|---|---|
| Oh 2024，MDA-MB-231 | 人源化 NSG 中 pembrolizumab vs IgG，每组 2 只。三个公开附件均为 PDF，PRJEB73786 为论文的 RNA-seq 存档。仓库已登记文章，当前记录里找不到该筛选的完整计数或基因分数。 | 缺完整公开筛选数据。 [论文](https://link.springer.com/article/10.1186/s12943-024-02068-x) |
| CMT167 2025，肺癌 | 抗 PD-1 vs IgG，每组 10 只；`mmc2.xlsx` 的基因结果页共 723 行（包含表头及注释），出处说明为显著耗竭/富集候选。数据声明为向作者合理申请。 | 公开部分按效应筛选，覆盖低于下限。 [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11699798/) · [公开基因表](https://pmc-oa-opendata.s3.amazonaws.com/PMC11699798.1/mmc2.xlsx) |
| Vasan 2026，KP 肺腺癌 | 原始文库规模与工作表统计见上。 | 1 个待补证比较。 [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13104462/) |
| Wang 2026，原位 LLC1 | 公开附件为一个 PDF，无可恢复全库的计数或基因级数据表；LLC1 与旧仓库 Griffin/Dubrot 模型标签重合，样本属另一项研究。 | 缺完整公开数据；如补齐，作为同模型跨研究敏感性分析。 [论文](https://jitc.bmj.com/content/14/8/e014673) |
| GL261 2026，胶质瘤 | 抗 PD-1 vs 同型对照，每组 12 只，对应 PRJNA1164273；WT vs Cd8 KO 每组 11 只，属于论文明确复用的 PRJNA822842。所复用的 Brie kinome 文库含约 714 个激酶，低于下限。 | 覆盖不足；重复发布的 Cd8 KO 臂不计新证据。 [论文](https://www.nature.com/articles/s41467-026-74124-7) · [原文库设计](https://pmc.ncbi.nlm.nih.gov/articles/PMC10033639/) |

## 扩展搜寻的判定

检索 2024–2026 年的 `in vivo CRISPR knockout`、`anti-PD-1`、`immunocompetent`、`organoid`、`T cell co-culture` 与 `sgRNA counts` 的组合。与仓库已有筛选 QC 元数据、实验清单、参考证据表及 Git 可搜索记录逐项核对。已用于既有训练的 Feng 2024 与已用于独立复核的 Watterson 2026 继续排除。

- **ADCY7 肝癌。** Hepa1-6 在 WT、Rag1-null 与 NSG 中确有明确对照。工作簿前两表分别为 1,452 和 1,788 个数据行，但作者明确报告其按观察到的 β 分数筛过第 3 区。将该集合标准化会把预筛选效应带进验证。 [论文](https://gut.bmj.com/content/74/1/128) · [公开工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC11671903.1/gutjnl-74-1-s002.xlsx)
- **USP14 肝癌。** Hepa1-6 体内文库报告 20,611 个靶基因。公开的 GSE208306 注册为 PLC/PRF/5 和 HepG2 的体外筛选，GSE208307 为患者单细胞。尚未定位体内各组的全覆盖公开计数。 [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12478181/) · [CRISPR 存档登记](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA859163)
- **METTL5 卵巢癌。** 公共体内 PD-1 vs 对照及 NSG vs 对照基因表各 693 行；公开的全库为体外筛选。 [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12697795/) · [GEO GSE267517](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267517)
- **MBTPS1 结直肠癌与 ENO1 膀胱癌。** 分别有 4,556 与 21,786 基因的文库，但公开图表与已定位的 RNA 数据不足以构建完整有符号效应表。 [MBTPS1](https://www.nature.com/articles/s41467-025-59193-4) · [ENO1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12261641/)
- **DNMT3A、CBX4、Uchl5、TNG260 与 MGAT1。** 主要体内对比的靶向文库低于 1,000 基因。MGAT1 公共计数表中 1,195 个标签里有 400 个只出现一次，其余 795 个标签各对应四条引导，不能将控制条目计作靶基因覆盖。 [DNMT3A](https://pmc.ncbi.nlm.nih.gov/articles/PMC13658228/) · [CBX4](https://pmc.ncbi.nlm.nih.gov/articles/PMC13178658/) · [Uchl5](https://www.nature.com/articles/s41467-025-63592-y) · [TNG260](https://pmc.ncbi.nlm.nih.gov/articles/PMC12521918/) · [MGAT1 GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE345281)
- **C9ORF50 与 RNF19A/RNF19B。** 前者公开全库计数，主筛选比较为免疫健全体内 MC38 对体外培养；这个对照同时改变生长环境。后者的大规模结果为旁系同源基因成对扰动，模型 B16、KPC、CT26、Renca 也在旧仓库出现。其成对效应不适合直接验证单基因评分。 [C9ORF50](https://pmc.ncbi.nlm.nih.gov/articles/PMC12747536/) · [旁系同源筛选](https://www.nature.com/articles/s41586-026-11404-8)
- **人 T 细胞体内全基因组筛选。** 文章附件包含 MAGeCK 结果。扰动侧是原代人 T 细胞，此资源仅可作为 Path B 外部证据候选。 [论文](https://www.nature.com/articles/s41586-026-10906-9)

[机器可读候选和来源清单](../results/tables/r3_translational/t3b_lockbox_manifest.csv)
