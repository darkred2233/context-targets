# Context-Targets：肿瘤免疫靶点的双轨正向发现与多维安全分诊

> **历史版本 · R4 / v2**　此处保留两轮方法学修正前的脚本、排名、图表与主稿，供版本对照。当前研究结论请参阅 [main 分支的 v3 分析](https://github.com/darkred2233/context-targets/tree/main)。原始脚本 09 的文档更新步骤依赖未公开的本地笔记，会改写 README，建议仅在副本中运行。

[全景文件与代码索引](PROJECT_INDEX.md) · [整合研究主稿 v2（含 R1–R4）](docs/Context-Targets_研究主稿.md) · [全景 Top-25 分诊总表](docs/R4_全景Top25分诊总表.md)

**2026-12-13 主稿重构、统一论文主图与一键查询工具。** 完成全阶段（Stage 1–7：D2/D1/Q1、R1–R4、P0/P1）整合主稿升级与 **6 张统一论文主图（[Fig 1–6](results/figures/manuscript/)）** 组装，正式确立“**重尾正向发现（Track 1：`Tail`）+ 多维安全与开发模态分诊（Track 2）**”双轨框架；严格基于已封存 R4 底表导出 [**全景 Tail Top-25 转化分诊总表**](docs/R4_全景Top25分诊总表.md)（[CSV](results/tables/r4/top25_tail_triage_summary.csv)），并配套只读一键查询工具 [`scripts/query_target.py`](scripts/query_target.py) 及离线交互卡片报告 [top25_interactive_report.html](results/tables/r4/top25_interactive_report.html)。

**2026-12-12 R4 正向发现与安全分诊。** 五项独立外部研究中，Top-50 净命中率为 Tail 33.76%、Global 32.23%、Kolde RRA 24.92%；Top-100 净命中率为 Global 24.73%、重尾分数 24.71%、完整 R4 15.90%、旧 T2 13.76%。现代 60 独立阳性集上，完整 R4 将 Top-100 外部风险污染由 RRA 的 11% 压至 0%（Holm p = 0.004）。历史回放新增层三种主方法均无 Top-100 命中。旧肿瘤硬门槛在混合临床面板上为 0/93，95% 上限 3.89%（<5%），新版 Max-Z 提醒为 3/93。T 预警组的 IUIS 联合免疫缺陷基因富集 4.58 倍（核心表 1 达 8.12 倍，p = 4.76 × 10⁻¹³）。临床联用回溯差异未达显著（65.2% vs 33.3%，OR = 3.75），患者配对耐药命中 5/11。[验证报告与复现](docs/R4_验证报告.md) · [主图](results/figures/r4/r4.png) · [候选档案](docs/R4_候选档案.md) · [临床回溯](docs/R4_临床回溯.md)

**2026-12-12 独立外部验证与等预算复核。** 5 项独立研究、10 个新模型对照臂中，预警组和未预警组的反向耐受率为 5.00% 和 4.04%（研究等权，单侧 p = 0.5625），未复现历史留出的明显差异。在训练全局分数 ≤ −2 的候选池内，R1 和环境最高分阈值在历史 76 折的预警标签完全一致。全训练部署仅覆盖 6 个已见预警基因，新基因泛化无法检验。[P0/P1 结果与复现](docs/P0_P1_验证报告.md) · [主图](results/figures/p0_p1/p0_p1.png)

**2026-12-11 R3 转化验证（T1–T3）。** T1 肿瘤侧门控对 49 个外部临床靶点误筛率点估计为 0%，但叠加 T 细胞硬门控后留出增敏保留率为 91.60%（低于 95% 预设线，Gate 1 未通过），后续以解耦版 T1b 封板；T2 纯生物评分在独立肿瘤/双区室参考集上净效用优于 Kolde RRA（+13 pp，p = 0.0060），但未优于全局均值（Gate 2 未通过）；T3A 在 Samstein 1,660 人免疫治疗队列中未检出风险集合 LOF 的较差生存方向（HR = 0.973，p = 0.625），MSK-CHORD 因时间零点与基线可比性限制按盲态规则未开启。[R3 T1 报告](docs/R3_T1_实验报告.md) · [R3 T2 报告](docs/R3_T2_实验报告.md) · [R3 T3 报告](docs/R3_T3_实验报告.md)

**2026-12-09 R2 共依赖借力排序研究。** R2 在既有留出基准上评估折内自适应和 DepMap 共依赖借力，包含无网络消融、10 次图置换、先验敏感性及七组外部面板；整体 Top-50 排序持平全局均值且真实网络未优于置换对照，高异质性 Top-500 池内自适应排序相对全局均值有改善。[R2 冻结协议](docs/R2_预注册.md) · [R2 实验报告与复现](docs/R2_CoEB_实验报告.md)

同一基因受到抑制后，肿瘤细胞在一种免疫环境中可能更容易被清除，在另一种环境中却可能更耐受。Context-Targets 整合公开的免疫 CRISPR 筛选、原代人 T 细胞扰动、患者单细胞转录组、临床免疫治疗队列与 ChEMBL 药物注释，系统评估**免疫靶点的环境依赖性、跨实验室排序的适用边界与反向耐药风险，以及临床转化的测量约束**。

**2026-12-07 门控与跨环境迁移。** 18 项研究的严格留出验证中，训练数据标记为预警的基因在留出臂上的反噬率为 17.88%，未预警组为 4.31%（仅限全局分数提示增敏的基因，研究等权，$p = 0.000645$）；事后剔除预设 MHC-I/IFN 与 GPI 轴后，留出反噬率仍为 15.89% vs 4.27%（名义单侧 $p = 0.00140$），A1 与 A2 各自显著高于未预警且两者未见明确差异。38 个测试臂中，分环境排序的 C 层最多只有 4 个基因，排序改善无法检验。在 Dubrot 的 8 个同模型配对中，体内免疫 → 体内 ICB 的 Top-100 保留率为 62.1%，反向为 64.4%。CTL 与体内 ICB 的对比仅能描述跨研究差异。[R1 门控验证与 H3 分解](docs/R1_模块一门控留出验证.md) · [Q1 迁移表与图 2F](docs/Q1_跨环境迁移.md) · [D2/D1 设计与方差诊断](docs/D2_D1_真实数据实验报告_2026-12-07.md)

**2026-12-03 因果分析补充。** 在 CheckMate 025 的 250 例 RNA 子集中，预设的 CD8 × 随机治疗组 OS 交互 HR 为 1.008（95% CI 0.728–1.396）；JAVELIN 的 726 例 PFS 验证亦未检出显著交互。214 个反转候选中，2 个在原环境对达到同方向的配对双阈值。这两个候选随后在独立的人结直肠癌类器官 CRC-09 中复核。CCNF 的两侧点估计符合预测，但 IFN-γ 一侧随引导和汇总方法而变；MRPS9 仅 TNF-α 一侧方向吻合。两项预设联合检验均未通过。[独立复核报告](results/independent_ccnf_mrps9/复核报告.md) · [复核代码与运行说明](results/independent_ccnf_mrps9/运行说明.md)

Lawson 另有 CTL 对未用 ICB 的体内免疫配对，晚期方向核验为 14/14，仍需区分体内免疫与 ICB 暴露。74 对预选遗传开关中，61 对通过 DML 与阴性对照校准的双重门槛。156 人的中介分析未检出 9p21.3 缺失经 CTL/IFN 评分影响生存的间接效应，两臂间接效应差为 −0.22 月（95% CI −1.61 至 +0.87）。[C0–C4 完整报告与复现步骤](docs/因果分析实验报告_2026-12-03.md) · [结果与敏感性分析](results/tables/causal/)

**核心发现（2026-12-01，18 项研究全量封板口径）**
- **数据与质控**：全库审计 **136** 条免疫 CRISPR 筛选，锁定 **74** 条全基因组双向核心筛选（肿瘤侧 **63** 条 / **18** 项独立研究，免疫细胞侧 **11** 条），其中肿瘤侧 **61** 条满足统一覆盖度与符号比例门槛；另保留 **15** 条外部靶向验证臂、**4** 条 NK 细胞清除对照与 **3** 条辅助筛选。[全库质控表](results/tables/module1/m1_screen_qc_audit_102.csv) · [12 月 1 日完整审计报告](docs/免疫环境实验结果_2026-12-01.md)
- **跨环境反转与噪声边界**：在去除 2D 内源生长依赖并排除泛必需基因的主口径下（18,063 个基因），双向阈值 ±2.5 检出 **214** 个方向反转候选基因，显著高于 1,000 次列置换中位数 70（单侧 $p = 0.001$），但**经验假发现率（eFDR）为 32.7%**。同环境拆分对照表明，仅 `CTL vs InVivo_ICB` 呈现高于组内拆分噪声的跨研究方向差异（2.56×–5.75×）；单基因独立留研究方向复现为 8/19（$p = 0.0775$）。
- **跨研究留出验证（LOSO）与适用边界**：在 **18 项独立研究、38 个测试臂、5 类环境**的严格双清零（同时排除测试研究与同名细胞模型）LOSO 中：
  - 主方法 `Context_Adaptive_EB_LOSO`（固定经验贝叶斯收缩）在研究级显著优于 `Standard_Kolde_RRA`——**Top-50 平均 Z 降低 0.375**（14/18 研究胜，双侧 Wilcoxon $p = 0.0237$），**反向耐药比例降低 5.21 个百分点**（研究等权 3.42% vs 8.62%，13/18 研究胜，$p = 0.0056$）；
  - 与 `Global_Immune_Avg` 相比，**跨环境总体持平**（研究级 $\Delta Z = -0.059$，$p = 0.899$），但在环境间呈显著分化：`CTL`（$\Delta Z = -0.722$）和 `InVivo_WT_Immune`（$\Delta Z = -0.603$）明显占优，而 `CAR-T`、`IFN-γ`、`NK` 弱于全局均值。对方法逐臂增益的线性混合模型估计，环境间方差为 0.3065、研究间为 0.0948，5 类随机环境在 10–50 项研究的功效模拟中均未达 80%；但在训练集预选的高异质性 500 基因池中，分环境方法能把增敏效应提升近一倍并压低反噬。
- **单细胞、临床边界与药理分层**：在去共线后的 6 个单药 ICB 基线队列（767 例 OS / 705 例 ORR）中，CD8 主效应显著阳性（OS $p = 0.017$，ORR $p = 0.0044$），预设的 `MHC-I 表达残差 × NK/CD8` 交互为清晰阴性（OS $p = 0.279$，ORR $p = 0.852$），明确了单药转录组队列的测量边界；ChEMBL 一级直接抑制剂风险分层锁定 **6** 个选择性直接抑制且 T 细胞安全/双效的候选靶点、**9** 个具多靶点/共靶必需风险的候选及 **3** 个靶点自身具 T 细胞误伤风险的候选。

仓库包含完整分析与审计代码、11 组主图（图 1–6）、功效模拟图及各模块 CSV 结果表。可直接浏览[研究图表](results/figures)、[统计结果](results/tables)、[12 月 1 日审计报告](docs/免疫环境实验结果_2026-12-01.md)与[原始数据文件清单](results/tables/four_layer_data_manifest.csv)。

---

## 一、数据来源与研究设计

| 数据层 | 主要数据 | 在分析中回答的问题 |
|---|---|---|
| 扰动实验 | 136 套免疫 CRISPR 筛选（含 BioGRID ORCS 2.0.18、手整人源/鼠源研究及 ICRAFT 新增 8 项合规研究）、DepMap 26Q3 2D 细胞系（1,361 株）、3D 类器官（18,159 基因）、DepMap 24Q4 多组学 | 基因扰动在何种条件下使肿瘤增敏？跨环境反转有多少超出噪声基线？同一扰动是否损伤原代人 T 细胞？ |
| 患者单细胞 | 黑色素瘤 GSE115978（32 例，7,186 细胞）与 GSE120575（32 例，16,173 免疫细胞），结直肠癌 GSE132465（23 例，47,285 细胞） | 靶点在目标细胞中是否可检出？患者是否具备实验对应的微环境条件？ |
| 临床免疫治疗 | 6 个基线单药 ICB 队列：IMvigor210（348 例）、Braun 2020（181 例单药）、Liu 2019（121 例）、Riaz 2017（51 例 Pre）、Gide 2019（41 例单药 Pre）、Hugo 2016（26 例去重基线） | 治疗前转录本可测性、病理分型一致性，以及预设 `MHC-I × NK/CD8` 机制交互在单药队列中的可验证边界 |
| 药物与药敏 | DGIdb、ChEMBL 33 一级直接作用记录、CIViC 及 CTRP 药敏数据（822 株细胞系、544 种化合物） | 哪些候选具备高选择性获批抑制剂？同一药物是否共抑制泛必需亚基或 T 细胞风险靶点？ |

**筛选质控与效应方向。** 按实验对照统一效应方向，肿瘤细胞侧与免疫细胞侧分别处理。136 套筛选中，74 套为全基因组双向核心筛选（肿瘤侧 63 套 / 18 项研究、免疫侧 11 套），34 套无符号/单向筛选、5 套小规模靶向库与 1 套小胶质细胞 FACS 被排除；15 套靶向筛选臂用于独立外部验证（含 `Gut 2024` 子集面板登记），4 套 NK 清除对照与 3 套辅助筛选单列。在肿瘤细胞筛选中，负 Z 值表示敲除使肿瘤对免疫压力更敏感，正值表示更耐受；在原代 T 细胞筛选中，负值表示损伤 T 细胞功能或适应度。

---

## 二、主要结果

### 1. 免疫环境依赖图谱与反转噪声审计（图 1–2）

五类核心发现环境为 `CAR-T_Coculture`、`CTL_Coculture`、`Cytokine_IFNg`、`Cytokine_TNFa` 与 `InVivo_ICB`，基因在至少 3 类环境中可测时纳入主图谱。

* **去混杂与零假设基线（主审计口径）**：先对各筛选去除 DepMap 2D 内源生长正相关斜率（`slope > 0.05`，共 14 条记录触发校正），再排除已知 2D 泛必需基因（Chronos 中位数 ≤ −0.6，剩余 18,063 个基因）。在双向阈值 ±2.5 下检出 **214** 个反转候选基因（活跃基因 2,053 个），显著高于 1,000 次独立列置换中位数 **70**（95% 零区间 55–87，单侧 $p = 0.001$），但 **eFDR 为 32.7%**（未去混杂的原始全基因口径 ±2.0 为 699/4,968、±2.5 为 331/2,872）。[置换明细](results/tables/december_audit/m1_permutations.csv) · [去混杂候选表](results/tables/december_audit/m1_flip_genes.csv)
* **同环境噪声对照与同研究复现**：在 ±2.5 阈值下，`CTL vs InVivo_ICB` 的跨环境反转率是同环境对半拆分基线的 **2.56×（Lawson）至 5.75×（Dubrot）**，而 `CTL vs NK` 未明显高于组内噪声（0.70×–1.38×）。在同研究多环境配对中，内部图谱可验证候选 71/100 方向一致，但严格留出被验证研究后为 8/19（$p = 0.0775$），跨双阈值复现为 0/19。[同环境拆分对照](results/tables/december_audit/m1_split_pairs.csv) · [同研究方向核验](results/tables/december_audit/m1_direction.csv)
* **代表性机制反转轴**：
  * **MHC-I / IFN-γ 轴**（`B2M`、`TAP1/2`、`STAT1`、`IFNGR1/2`）：在 CTL 中强耐受，在保留 NK 的体内模型与 NK 共培养中转增敏；Dubrot NK 清除对照（CT26、KPC）显示清除 NK 后两个模型的增敏幅度均减弱（如 `B2M` 在 CT26 由 −9.09 减弱至 −4.57，KPC 由 −5.33 减弱至 −2.30）。[NK 清除对照](results/tables/december_audit/m1_depletion.csv)
  * **GPI 锚定合成轴**（`GPAA1`、`PIGS`、`PIGW`、`PIGK`、`PIGT`、`PIGU`）：在靶向 GPI 锚定抗原 MSLN 的 `Hagel 2022` CAR-T 筛选中一致强耐药（+8.06 至 +11.77），而在 `Larson/Wang`（跨膜靶点）中接近 0、在 `Lawson` CTL 中一致增敏（−1.76 至 −3.65），提示一种机制解释；CAR-T 与研究标签完全共线，当前设计无法单独估出其跨环境效应。[GPI 逐模型表](results/tables/december_audit/m1_gpi.csv)
* **三类候选靶点与 CTRP 药敏交叉验证**（基于更新后的 18 研究图谱 [m1_context_scorecard_master.csv](results/tables/module1/m1_context_scorecard_master.csv)）：

| 候选类别 | 判定依据 | 结果 |
|---|---|---|
| [环境特异性增敏靶点](results/tables/module1/m1_hidden_context_gems_tcell_safe.csv) | 最强环境 Z ≤ −3.5，特异性差 ≥ 3.0，全局均排名前 300 之外，非 2D 泛必需且 T 细胞安全 | **386** 个（61 个关联获批药；TNF-α 192、IFN-γ 76、CTL 63、体内 ICB 40、CAR-T 15） |
| [双效候选靶点](results/tables/module1/m1_dual_benefit_targets.csv) | 肿瘤增敏（Z ≤ −3.0）且原代 T 细胞功能增强，非 2D 泛必需 | **201** 个（33 个关联获批药，如 `NCSTN`、`TRAF2`、`RNF40`） |
| [T 细胞功能受损风险靶点](results/tables/module1/m1_friendly_fire_mines.csv) | 肿瘤增敏（Z ≤ −3.0）但原代 T 细胞筛选提示功能受损 | **106** 个（其中 83 个非 2D 泛必需，如 `JAK1`、`TRAF6`、`MAP3K7`） |

在 458 对基因–药物配对中，**51 对**达到预设 CTRP 药敏一致性标准（Spearman $\rho \le -0.15$，FDR < 0.05）。[药敏交叉验证表](results/tables/module1/m1_ctrp_crispr_crossval.csv)

---

### 2. 跨研究留出基准、异质性分化与功效边界（图 3）

定量基准严格排除测试研究及跨全环境同名细胞模型（双清零 LOSO），并在相同非泛必需候选基因池上对比分环境方法与三类标准全局聚合基线。

* **严格跨研究 LOSO（18 项研究、38 个测试臂、5 类环境，主结论）**：

| 排序方法 | 逐臂 Top-50 平均 Z | 逐臂增敏命中率 | 逐臂反向耐受率 | AUPRC | 研究级对比主方法（$n = 18$，双侧 Wilcoxon） |
|---|---:|---:|---:|---:|---|
| **Context_Adaptive_EB_LOSO（主方法）** | **−1.205** | **23.63%** | **3.32%** | 0.0594 | 基准主方法（逐臂均值 Z 与净效用 U1/U2 最优） |
| `Het_EB`（基因级异质性收缩消融） | −1.171 | 23.10% | 3.80% | 0.0620 | 对 RRA 反向率降 4.11 pp（$p = 0.0208$）；对 Global 持平（$p = 0.580$） |
| `Context_Matched_LOSO` | −1.152 | 22.26% | 3.37% | 0.0577 | 无全局收缩的分环境纯基线 |
| `Global_Immune_Avg` | −0.935 | 23.21% | 4.47% | 0.0592 | 主方法研究级 $\Delta Z = -0.059$（8/18 胜，$p = 0.899$，总体持平） |
| `Global_Median_Rank` | −0.797 | 20.47% | 4.89% | 0.0553 | 主方法反向率降 1.52 pp（12/18 胜，$p = 0.0155$） |
| `Standard_Kolde_RRA` | −0.599 | 23.58% | 9.58% | 0.0644 | **主方法 $\Delta Z = -0.375$（14/18 胜，$p = 0.0237$）；反向率降 5.21 pp（13/18 胜，$p = 0.0056$）** |

[逐臂 LOSO 表](results/tables/module2/m2_all_contexts_strict_loso_benchmark.csv) · [研究级配对表](results/tables/module2/m2_all_contexts_loso_study_level.csv) · [12 月审计全方法对照](results/tables/december_audit/m2_paired.csv)

* **为何与全局均值总体持平（环境分化 + 混合模型功效边界）**：
  * **按环境分化**：`CTL`（7 项研究，$\Delta Z = -0.722$）和 `InVivo_WT_Immune`（2 项研究，$\Delta Z = -0.603$）分环境方法大胜；而 `CAR-T`（6 项研究，同环境内部 $\rho = 0.009$）、`IFN-γ`、`NK`（同环境 $\rho = 0.011$）反而由全局均值占优。环境一致性指数（CAI）与分环境增益在 35 个可估臂上显著相关（$\rho = -0.456$，$p = 0.0059$）。
  * **高异质性基因池与去 MHC-I/IFN 敏感性**：在训练集预选的高异质性 Top-500 基因池内，`Fixed_EB` 组内 Top-50 平均 Z 达 **−1.058**（反向率 3.1%），接近 `Global_Immune_Avg`（−0.580，6.6%）与 `Kolde_RRA`（−0.454，10.1%）的两倍净增敏效应。剔除 14 个经典 MHC-I/IFN 基因后，各方法反向率趋同（3.37% vs 3.37% vs 4.53%，对 RRA $p = 0.0502$），净杀伤与全局均值持平（−1.073 vs −1.069）。[非 MHC-I/IFN 敏感性表](results/tables/module2/m2_loso_non_mhc_ifn_sensitivity.csv)
  * **混合效应方差分解与功效模拟**：以研究和环境为交叉随机截距拟合逐臂差值，`top50_mean_z` 的**环境间方差（0.3065）与残差方差（0.3095）远高于研究间方差（0.0948）**。在 5 类随机环境、总研究数 10–50 项的蒙特卡洛模拟中，三个目标效应（−0.15 / −0.25 / −0.35）的功效均停留在 7%–19%，无法达到 80%。这表明“跨所有免疫环境求单一平均增益”受限于环境分化本身，而非单纯研究数不足。[LMM 拟合](results/tables/december_audit/m2_lmm.csv) · [功效模拟曲线](results/tables/december_audit/power.png)
* **按模型留出（LOMO，同实验体系泛化上界）与外部靶向面板**：36 臂 / 23 模型 LOMO 中，`Context_Adaptive_EB` Top-50 命中率 **30.56%**（9.47× 富集）、平均 Z **−1.636**（vs Global $\Delta Z = -0.141$，$p = 0.152$；AUPRC $p = 0.0042$）。在 Frangieh、Ramos、Martin 7 组外部靶向面板中，`Context_Adaptive_EB` 在 **6/7** 组均值 Z 优于 `Kolde_RRA`（`Ramos_InVivo` 中 RRA 更优，−1.66 vs −1.48；`Martin_CT26` 全方法为正值）。[LOMO 表](results/tables/module2/m2_lomo_benchmark_per_model.csv) · [外部面板表](results/tables/module2/m2_external_human_frangieh_benchmark.csv)
* **分子开关发现与独立验证**：DepMap 70% 发现集检出 **287** 对控混杂显著开关（FDR < 0.05），在 30% 未见过细胞系中 **94.4%（271/287）**方向一致、**54.0%（155/287）**方向一致且名义 $p < 0.05$。[验证开关表](results/tables/module2/m2_validated_activation_switches_fdr05.csv)

---

### 3. 患者单细胞表达可测性与微环境匹配（图 4）

* **`SKCM_GSE115978`（32 例）**：15 例因恶性细胞 $<15$ 标为 `Insufficient_Data`。其余 17 例共 652 组可评估患者–靶点配对中，**33.3%（217）**满足条件支持、**34.7%（226）**微环境不匹配、**32.1%（209）**触发 T 细胞误伤预警。在单细胞层检验恶性细胞特异 MHC-I 与 NK 占比的关系，低 MHC-I 且高 NK/CD8 亚群仅 2/16 例（每例仅捕获 2 个 NK 细胞），不足以推断疗效。[单细胞审计表](results/tables/module3/m3_gse115978_patient_target_audit.csv) · [单细胞 MHC-I 计数](results/tables/december_audit/m4_sc.csv)
* **`SKCM_GSE120575`（16,173 免疫细胞）**：无应答者 CD8+ T 细胞中 `RNF40`（名义 $p = 0.0134$，FDR = 0.121）与 `TRAF2`（$p = 0.0450$，FDR = 0.203）呈上调趋势；单靠 CD8+ T 细胞 RNA 检出率无法区分误伤靶点与安全偏科靶点（$p = 0.219$），须结合原代 T 细胞扰动数据判定。[免疫细胞审计表](results/tables/module3/m3_gse120575_immune_target_audit.csv)

---

### 4. 单药临床队列边界与 ChEMBL 药理风险分层（图 5–6）

* **单药 ICB 基线消融与预设机制交互（阴性边界明确）**：
  * 5 队列原始消融中，微环境本身主导单药应答区分（`Score_TME_Only` AUC = 0.5704），未扰动靶基因负担不独立预测单药结局（AUC = 0.4742），18 个候选靶点的单基因 OS Cox 关联经校正后全部不显著（最小 FDR = 0.385）。
  * 补回 `Gide 2019`（41 例单药 Pre）与 `Riaz 2017` 结局、清洗 `Hugo 2016` 治疗中样本及双活检后，在 **6 个基线单药队列（767 例 OS / 486 死亡；705 例 ORR / 197 应答）**上检验去共线后的预设假设 `MHC-I 残差 × (NK_Pure − CD8_Pure)`：阳性对照 `CD8_Pure` 显著关联更好 OS（HR = 0.888，$p = 0.0173$）与更高应答（OR = 1.300，$p = 0.0044$），但**交互项清晰为阴性**（OS HR = 0.937，$p = 0.279$；ORR OR = 0.977，$p = 0.852$）；3 队列可配对基因组功能缺失携带者仅 3 例，无法稳定估计交互。[6 队列模型表](results/tables/december_audit/m4_models.csv) · [共线性诊断表](results/tables/december_audit/m4_cohorts.csv)
* **ChEMBL 一级直接抑制机制三档分层（18 个规则入选候选靶点）**：
  1. **高选择性直接抑制剂 + T 细胞安全/双效（6 个）**：`GSK3B`（lithium citrate）、`JAK2`（fedratinib，IMvigor210 炎症型阳性对照 FDR $= 8.4 \times 10^{-7}$）、`NCSTN`（nirogacestat，CTRP 一致，在 ICB 应答者中表达更高，FDR = 0.035）、`TNF`（golimumab）、`EGLN1`（roxadustat）、`IFNAR1`（anifrolumab）。
  2. **单基因安全但对应药物具多靶点/共靶必需风险（9 个，图 6D 按药去重为 4 条）**：`TUBA1A`（paclitaxel，15 靶点）、`HDAC1`（vorinostat，共靶必需基因 `HDAC3`）、以及 `NDUFC2/V1/A4/A10/V2/S8/AF2`（metformin，51 个线粒体亚基）。
  3. **靶点本身触发原代 T 细胞误伤预警（3 个）**：`JAK1`（filgotinib）、`NDUFB8`（metformin）、`POLE3`（cytarabine）。

[18 个候选靶点药理路线图](results/tables/module4/m4_master_4layer_drug_roadmap.csv)

---

### 5. 临床辅助验证：CausalPFN 能否识别治疗获益差异？

在跨研究靶点排序与独立复核之后，我们用已发表的 CausalPFN 做患者层面的敏感性分析。在 CheckMate 025 的 250 例 RNA 子集中，模型使用治疗前的 8 项特征，估计纳武利尤单抗相对依维莫司在前 24 个月的平均生存获益是否随患者特征而变。

在预设 CD8 确实影响治疗获益的两种模拟中，CD8 单交互模型的估计误差为 2.13 和 2.06 个月，CausalPFN 为 3.05 和 2.82 个月。用真实结局做 10 次拆分评估，两种方法均未能稳定区分获益较多的患者。这项辅助分析界定了现有数据支持的临床推断范围。[CausalPFN 方法与结果](docs/CausalPFN_方法与结果.md) · [C0–C4 因果分析报告](docs/因果分析实验报告_2026-12-03.md) · [C0/C1 对比汇总图](results/figures/causal/causalpfn_benchmark_and_cm025.png) · [模拟结果](results/tables/causal/c0_semisynthetic_summary.csv) · [临床验证结果](results/tables/causal/c1_step7_split_summary.csv) · [模型代码](scripts/causal_learners.py)

## 三、图表索引

同名 PDF 文件保存在各模块目录下，下列链接直接预览 PNG。主表沿用[研究主稿](docs/Context-Targets_研究主稿.md)的最新图表编号；早期模块一存档图与临床/敏感性补图单列在下方补充索引中。

### 统一论文主图索引（2026-12-13 整合主稿 v2，[results/figures/manuscript/](results/figures/manuscript)）

| 图号 | 主题 | 内容（点击预览 PNG，同名 PDF 同目录） |
|---|---|---|
| 图 1 | 设计边界与方差 | [核心 47 臂 D2 设计等级、D1 分数方差分解与 Q1 跨环境迁移](results/figures/manuscript/fig1.png) |
| 图 2 | 留出基准与预警边界 | [18 研究严格留出对比、R1 历史留出 vs P0 外部盲测与 P1 等预算复核](results/figures/manuscript/fig2.png) |
| 图 3 | 重尾发现与双轨解耦 | [外部 5 研究净命中、现代 60 阳性与降险、R4 消融与 2022 时间回放](results/figures/manuscript/fig3.png) |
| 图 4 | 好靶点保护与区室边界 | [扩充 93 临床 IO 靶点精确区间、18,657 留出命中分诊与三区室覆盖](results/figures/manuscript/fig4.png) |
| 图 5 | 真实世界多维安全审计 | [IUIS 2024 人类免疫缺陷富集、1,042 项联用试验回溯与临床配对耐药召回](results/figures/manuscript/fig5.png) |
| 图 6 | 全景转化靶点谱 | [Tail Top-25 双轨发现强度、四路径安全分诊与六环境稳健 Z 热图](results/figures/manuscript/fig6.png) |

### 早期分阶段主图索引

| 图号 | 内容 |
|---|---|
| R4 独立主图 | [R4 正向发现、AP、临床 93 区间与 IUIS 富集（39）](results/figures/r4/r4.png) |
| 图 1 | [A–B 不同环境效应相关性与方向反转](results/figures/module1/fig1_context_atlas_overview.png) · [C–D 环境特异性增敏与全局排名](results/figures/module1/fig1_hidden_context_gems.png) |
| 图 2 | [A–C 环境对比的设计边界（D2）](results/figures/diagnostics/d2_identifiability_map.png) · [D–E 基因分数的方差分解（D1）](results/figures/diagnostics/d1_variance_partition.png) · [F 跨环境与同环境保留率（Q1）](results/figures/diagnostics/q1_transfer.png) |
| 图 3 | [A–B 按模型留出与外部筛选结果](results/figures/module2/fig3_external_benchmark.png) · [C–D 分子特征与基因依赖性](results/figures/module2/fig3_activation_switches.png) · [E 18 研究严格按研究留出比较](results/figures/module2/fig3_strict_loso_all_contexts.png) · [F–H 分层排序、预警与稳定性（R1）](results/figures/router/r1_strict_panels.png) |
| 图 4 | [A–B 患者单细胞样本与候选靶点匹配](results/figures/module3/fig4_sc_patient_matching.png) · [C–D 免疫细胞靶点表达与 ICB 应答](results/figures/module3/fig4_sc_friendly_fire_icb.png) |
| 图 5 | [A–C 单药 ICB 队列的应答与生存消融](results/figures/module4/fig5_clinical_icb_validation.png) |
| 图 6 | [A–D 候选靶点可测性、病理分型、9p21.3 缺失与药物作用机制](results/figures/module4/fig6_context_interaction_and_drugs.png) |

### 补充图与历史存档图

| 类别 | 内容 |
|---|---|
| P0/P1 外部验证与等预算复核 | [外部 5 研究反向耐受率及等预算对比（29b）](results/figures/p0_p1/p0_p1.png) |
| R3 转化验证 | [T1 两级门控误筛率与反噬召回 Pareto 前沿（21）](results/figures/r3_translational/t1_pareto_curve.png) |
| R2 共依赖排序 | [R2 严格折主对比、训练权重与外部面板（20）](results/figures/r2_coeb/r2_coeb_benchmark.png) |
| R1 事后分解补图 | [H3 机制轴剔除、A1/A2 分层与五类测试环境分解（18c）](results/figures/router/r1_h3_decomposition.png) |
| 临床与 CausalPFN 补图 | [CheckMate 025 KM 曲线](results/figures/causal/S-C1a_cm025_km.png) · [CD8 三分位 RMST 获益差](results/figures/causal/S-C1b_cd8_tertiles.png) · [CausalPFN C0 模拟与 C1 拆分汇总](results/figures/causal/causalpfn_benchmark_and_cm025.png) |
| 功效模拟补图 | [混合效应模型逐臂增益功效模拟曲线](results/tables/december_audit/power.png) |
| 早期模块一存档图 | [肿瘤增敏与原代 T 细胞功能象限](results/figures/module1/fig2_friendly_fire_quadrant.png) · [NK 细胞清除对照与药物覆盖](results/figures/module1/fig2_nk_flip_and_druggability.png) |

---

## 四、项目目录与完整复现命令

| 目录 | 内容 |
|---|---|
| [PROJECT_INDEX.md](PROJECT_INDEX.md) | 脚本、文档、结果目录与 SHA-256 封存红线全景索引 |
| `data_raw/`、`data_processed/` | 本地原始公开数据与标准化缓存（由 `.gitignore` 忽略，清单见 [four_layer_data_manifest.csv](results/tables/four_layer_data_manifest.csv)） |
| [scripts/](scripts) | 数据清洗与主分析（`00`–`09`）、因果分析（`10`–`15`）、D2/D1/R1/Q1（`16`–`19`）、R2（`20a`–`20`）、R3 T1–T3（`21a`–`24c`）、P0/P1（`25`–`29b`）及 5 个共享模块 |
| [results/figures/](results/figures) · [results/tables/](results/tables) | 主图 1–6、补图及全部 11 个结果表子目录（`module1`–`4`、`december_audit`、`causal`、`diagnostics`、`router`、`r2_coeb`、`r3_translational`、`p0_p1`） |
| [docs/](docs) | [全景索引](PROJECT_INDEX.md) · [P0/P1 报告](docs/P0_P1_验证报告.md) · [R3 T1/T2/T3](docs/R3_T1_实验报告.md) · [R2 报告](docs/R2_CoEB_实验报告.md) · [研究主稿](docs/Context-Targets_研究主稿.md) · [R1 门控验证](docs/R1_模块一门控留出验证.md) · [D2/D1 诊断](docs/D2_D1_真实数据实验报告_2026-12-07.md) · [Q1 迁移](docs/Q1_跨环境迁移.md) · [因果报告](docs/因果分析实验报告_2026-12-03.md) · [12 月 1 日审计](docs/免疫环境实验结果_2026-12-01.md) |

在项目根目录按顺序运行以下命令可完整复现全部主图、主表与 12 月审计报告（固定随机种子 `20261201`）：

```powershell
python -m pip install -r requirements.txt
python scripts/00_check_env.py

# 1. 数据盘点与四层清洗（含 ICRAFT 合规扩充）
python scripts/01_inventory_all_layers.py
python scripts/01b_icraft_audit.py
python scripts/02_clean_layer1_crispr.py
python scripts/03_clean_layer3_clinical_icb.py
python scripts/04_clean_layer2_sc_and_layer4_drugs.py

# 2. 主分析模块（生成图 1–6 及主表）
python scripts/05_module1_context_atlas.py
python scripts/06_module2_switches_and_benchmark.py
python scripts/07_module3_sc_patient_matching.py
python scripts/08_module4_clinical_icb_validation.py

# 3. 预设审计（反转噪声基线、Het-EB 与功效模拟、6 队列去共线临床交互及汇总报告）
python scripts/05b_module1_flip_null_audit.py
python scripts/05b_module1_flip_null_audit.py --uniform-qc
python scripts/06b_module2_heterogeneity_eb_and_power.py
python scripts/06b_module2_heterogeneity_eb_and_power.py --uniform-qc
python scripts/08b_module4_mhci_nk_interaction.py
python scripts/09_december_audit_report.py

# 4. D2 / D1 诊断、R1 严格与研究留出验证、Q1 迁移
python scripts/16_diag_d2_identifiability_map.py
python scripts/17_diag_d1_variance_decomposition.py
python scripts/18_router_m1_gates_m2.py --workers 6
python scripts/18b_router_results.py
# 已有封存的 R1 底表时，可以单独运行 18c
python scripts/18c_router_h3_decomposition.py
python scripts/19_crosscontext_transfer.py
# 5. R2 共依赖网络借力排序（需先就绪 CORUM 文件，详见 docs/R2_CoEB_实验报告.md）
python scripts/20a_build_coessential_graph.py
python scripts/20_r2_coessential_eb_benchmark.py

# 6. R3 转化验证（T1 / T1b / T2 / T3A / T3C）
python scripts/21a_curate_io_target_benchmark.py
python scripts/21_t1_good_target_protection_and_two_tier_gate.py --freeze 46ae322
python scripts/21b_t1_orthogonal_gate_seal.py --freeze aba3f13
python scripts/22_t2_translatable_target_discovery.py --freeze 570ef61
python scripts/22a_fetch_opentargets_chembl_phase.py
python scripts/22_t2_translatable_target_discovery.py --freeze 570ef61 --drug-roadmap-only
python scripts/22b_t2_roadmap_quality.py --date 2026-12-11
python scripts/23_t3a_clinical_lof_validation.py --freeze 9ab46f8
python scripts/24c_t3c_clinical_trial_audit.py --date 2026-12-11

# 7. P0 独立外部验证与 P1 等预算复核（已保留结果时可直接运行最后两条核查与绘图）
python scripts/25_r1_equal_budget.py
python scripts/26_p0_power.py
python scripts/27_p0_blind_audit.py
python scripts/28_p0_external.py --seal
python scripts/28b_p0_run.py --adapter-sha256 74d55774b1d934c515a5731af79b6972b0463ba1673817d5fcb0c39d65363401
python scripts/29_verify_p0_p1.py -v
python scripts/29b_p0_p1_figure.py

# 8. R4 重尾正向发现、真实世界安全审计、全景 Top-25 与论文统一主图 Fig 1-6
python scripts/30_r4_discover.py
python scripts/38_r4_diagnostics.py
python scripts/39_r4_figure.py
python scripts/40_r4_top25_triage_table.py
python scripts/41_assemble_manuscript_figures.py

# 9. 一键靶点查询工具（只读封存 R4 底表，支持命令行卡片与离线 HTML 导出）
python scripts/query_target.py --genes TRAF2 ATG9A PTPN2 SOCS1 IKBKG ADAR RIPK1 B2M
python scripts/query_target.py --top 25 --html results/tables/r4/top25_interactive_report.html
```

**因果分析（10–15）。** 按报告中的依赖、输入下载及 Python/R 顺序执行。各阶段入口为 [10 模拟](scripts/10_causal_c0_semisynthetic.py)、[11 临床数据准备](scripts/11_causal_c1_cm025_prepare.py)、[12 筛选配对](scripts/12_causal_c2_within_study_context.py)、[13 分子开关](scripts/13_causal_c3_depmap_dml.py)、[14 中介分析](scripts/14_causal_c4_mediation.py)、[15 结果校验](scripts/15_causal_verify.py)。[完整复现顺序](docs/因果分析实验报告_2026-12-03.md#复现)

## 许可

项目代码与自行生成的汇总结果采用 [MIT 许可证](LICENSE)。第三方数据的使用和引用遵循各数据源的许可条款。
