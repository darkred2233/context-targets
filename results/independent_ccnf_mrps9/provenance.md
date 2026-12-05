# CRC-09 数据溯源与样本判读

核查日期为 2026 年 12 月 3 日。样本设计依据文献、注册记录和作者比较名称登记，IFN 对照的跨表身份另外用原始测序和全库基因分数核实。原始文件名、下载地址、字节数和 SHA-256 见 [sources.csv](sources.csv)。[欧洲核苷酸档案](https://www.ebi.ac.uk/ena/browser/view/PRJEB88076) ｜ [正式论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12866162/)

## 患者和数据的独立性

- Veninga 博士论文第 3 章 PDF 第 50 页将该项目标为准备中的手稿。Picco 与 Veninga 为共同第一作者。章节记载一位人结直肠癌患者的 CRC-09 类器官、同一患者的 T 细胞、MinLibCas9 文库、两次培养、两轮 T 细胞筛选，另有 IFN 与 TNF 单独处理。CRC-12 属于另一位患者，章节中只有 CRC-09 有额外的全基因组 TNF 筛选。[学位论文第 3 章](https://pure.umcutrecht.nl/ws/portalfiles/portal/392110463/phd_thesis_vivien_veninga_final_-_65f1874bd436b.pdf#page=50)
- Watterson 等发表于 2026 年 1 月的正式论文称该模型为 CRC-9。两篇文献的模型、文库、处理、收样和研究团队高度重合。论文的作者贡献记载 Picco、Vieira 和 Watterson 完成类器官实验，Veninga 和 Cattaneo 开发类器官及自体 T 细胞材料和方法。正式论文 S6 将项目列为 IFUNCONC、SequenceScape 6328、Project 2528、ERP171215。博士论文章节没有可逐瓶核验的登录号清单或原始文件哈希，无法逐一证明每瓶培养样本与学位论文一一相同。本复核采用公开提交的那一套样本，两份文献只计一份 CRC-09 验证。[作者贡献声明](https://pmc.ncbi.nlm.nih.gov/articles/PMC12866162/#sec6) ｜ [数据可用性声明](https://pmc.ncbi.nlm.nih.gov/articles/PMC12866162/#sec4.3)
- Lawson 研究（PMID 32968282）使用小鼠 RenCa；当前提交来自 Wellcome Sanger Institute 的人结直肠癌类器官。发现项目的设计清单和逐筛选质控均不含 Watterson、其 PMID 41564866 或 CRC-9。核对归档的原项目表后，保留亲本筛选中的两项候选与原先方向，独立效应用新数据计算。比较分组及发现文件的核查详见 [discovery_audit.csv](discovery_audit.csv)。附件之间和 ENA/SRA 之间的不同文件格式不产生新的独立实验。[Lawson 原始论文](https://pubmed.ncbi.nlm.nih.gov/32968282/)

## 收样、对照及分析单位

| 同一患者的终点 | 处理与对照在 S7 的名称 | 时长与重复 |
|---|---|---|
| IFN-γ | CRC_9_IFNg_A 或 B，与相应 CRC_9_Ctrl_IFNg_A 或 B 比较 | 方法给单因子实验 9–10 天，图 2A 简写 10 天。具体每瓶天数未列 |
| TNF-α | CRC_9_TNFa_A 或 B，与相应 CRC_9_CTRL_TNFa_A 或 B 比较 | 同一单因子实验的 9–10 天窗口，单独设置对照 |
| 自体 T 细胞第一轮（主要终点） | CRC_9_TCells_A 或 B，与相应 CRC_9_Ctrl_TCells_A 或 B 比较 | 每轮接触 72 小时，此后进行类器官扩增再收样。各样本从起始到收样的精确天数未列 |
| 自体 T 细胞第二轮（敏感性分析） | CRC_9_TCells_A1 或 B1，与相应 CRC_9_Ctrl_TCells_A1 或 B1 比较 | 延续第一轮同一批次，第二次接触后再扩增，各瓶扩增时间未列 |
| 起始材料 | CRC_9_T0_D14；另有通用质粒计数 plasmid_minlib_v1.sample | T0 和质粒用于检查起始丰度。质粒不在 CRC-9 项目的 17 个细胞样本中 |

作者代码第 2368–2411 行将无数字后缀标为第一次暴露，将 A1/B1 标为第二次暴露。S2 可见同一环境与对应轮次的单重复比较，图 2B 和正文说明 T 细胞筛选为不同日期的两个独立实验，使用同一患者的两批 T 细胞。不能由相同字母推断三个环境共用一个起始培养瓶。两轮使用同批 T 细胞，属于同一培养系列。作者写明筛选使用去除烟酰胺的类器官培养基。每种处理的 A、B 与其匹配对照分别建档，各项处理拥有各自的对照样本。[作者版本化的代码](https://github.com/MatthewACoelho/Watterson_etal_CRISPR_analysis/blob/v1.0.0/pan_analysis_IFN_230724.Rmd#L2368-L2411) ｜ [图 2 与方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC12866162/)

ENA 与 SRA 两份原始登记的 42 个 ERR 号完全一致。ENA 有 17 个不同的样本标题，每个标题对应单独一个 BioSample，每个 FASTQ 的 MD5 唯一。TNF 组的每个样本有四个技术测序 run，其余 CRC-9 样本各有两个。S7 已按样本给出一列计数。原始读数总量可由登记的 read_count 检查，只有映射到引导的读数进入 S7；S1 提供作者质控。ENA 的项目说明明确测定的是引导片段，SRA 的宽泛 WGS 标签不代表这个分析使用肿瘤基因表达。[ENA 逐 run 记录](https://www.ebi.ac.uk/ena/browser/view/PRJEB88076) ｜ [SRA 逐 run 记录](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJEB88076)

## IFN 对照标记的额外核对

只有 IFN 两个对照的样本总深度在正式附件间对调。S7 中 A、B 各有 12,630,260 和 12,121,846 个映射读数；S1 给两份同名样本的数字顺序相反。作者代码在第 2943 行起重命名 IFN 对照和处理，最终输出的 S2 将旧名中 Hi 对照与 Lo 处理 A 的比较改记为 A，将旧名中 Lo 对照与 Lo 处理 B 的比较改记为 B。这里的 A、B 继承作者发布的命名。仅凭总深度无法给两瓶判定身份；ENA 的独立登记及逐样本读数核对用于区分 S1 与 S7。两份对照都属于 IFN 实验，两份均进入成组比较。[S1 与 S7 的逐样本深度核对](counts_vs_publisher_qc.csv) ｜ [作者原代码第 2943 行起](https://github.com/MatthewACoelho/Watterson_etal_CRISPR_analysis/blob/v1.0.0/pan_analysis_IFN_230724.Rmd#L2943-L2953)

排除 CCNF、MRPS9、非靶向和未通过唯一映射的引导后，用两个 IFN 对照都读到的引导检查作者实际使用哪份对照。把每条引导的处理与对照 CPM 各加 1 后取 log₂ 比值，再按基因求均值；与 S2 的每次培养 LFC 在同一批 18,573 个基因上比较。A、B 按 S7 同名配对时，Spearman 相关分别为 0.9870 和 0.9875，交换两份 S7 对照则为 0.7866 和 0.7852。两组按同名配对的中位绝对误差为 0.0206 和 0.0217 log₂，交换后为 0.2169 和 0.2138。由此可判定 S2 的逐重复结果跟随 S7 同名配对。这只能定位作者计算时的配对；与 ENA 样本登记的对应关系由另外四个原始测序文件核实。[S2 与 S7 的逐重复对照检查](ifn_author_pairing_audit.csv) ｜ [重算代码](audit_ifn_author_pairs.py)

ENA 登记的两个 A 技术 run 合并后，与 S7 标作 B 的 37,718 条非候选引导计数逐项完全相同。ENA 登记的 B 同理与 S7 标作 A 的 37,718 项完全相同。结合上面的 S2 交叉核对，可以区分登记名称与作者分析所用名称；这两套公开命名相反。主分析沿用 S2 中作者定义的比较，交换对照和不配对的分析用来检查这项不确定性。缺少原始实验室分瓶记录，无法仅凭公开数据断定物理培养的真实对应关系。[原始测序与 S7 的逐样本核查](ifn_control_label_audit.csv)

## 效应和符号

S2 的 CRC-9 列族以比较名结尾加上 _lfc、_Pval、_fdr、_rank 或 _neglog10Pval。使用 Ctrl_IFNg_A_B、CTRL_TNFa_A_B、Ctrl_TCells_A_B 与 Ctrl_TCells_A1_B1 各自针对相应处理的比较。各列把 Ctrl 写在 vs 前面；作者方法明确 MAGeCK 效应正数代表富集，负数代表更易减少。作者代码也将这些列的轴标为“处理相对对照”。方向另以读数和受体参照核实，包括 IFNGR1、IFNGR2 的 IFN 筛选和 TNFRSF1A 的 TNF 筛选。S2 的 _Pval 直接作为作者报告的 p 列保留；主检验的原始双侧 p 由预设计数模型产生。学位论文图中的 DrugZ normZ 与 S2 的作者 log₂ 变化为不同尺度。图注、列标题与方法中同一比较的书写顺序略有不同，以已知参照和样本计数核实生物学方向。[S2 已处理数据](https://ars.els-cdn.com/content/image/1-s2.0-S266637912500638X-mmc3.xlsx) ｜ [学位论文第 57 页](https://pure.umcutrecht.nl/ws/portalfiles/portal/392110463/phd_thesis_vivien_veninga_final_-_65f1874bd436b.pdf#page=57)

Figure 2A 将模型筛选概括为约十天，正文同时给出 T 细胞实际接触及此后的培养过程。在本次比较中，两种单因子的观察窗口相近。T 细胞接触加后续扩增和连续 9–10 天的 TNF 处理不具有相同的暴露时间，MRPS9 两侧应分别解释。
