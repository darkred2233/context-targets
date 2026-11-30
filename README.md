# Context-Targets：基于多维扰动实验与特定肿瘤微环境的治疗靶点发现及患者匹配框架

> **项目定位**：纯干实验计算肿瘤免疫学研究工程  
> **数据闭环**：100% 公开四层多组学数据（多情境免疫/内源 CRISPR 扰动 → 患者单细胞图谱 → 多队列临床 ICB 免疫治疗结局 → 药物成药性与药敏数据库）  
> **工程状态**：四层数据清洗 + 四大分析模块（Figure 1 – Figure 6 共 **11 组发表级主图** 与 **30+ 份统计结果表**）已全量跑通并通过零泄露、跨实验室 LOSO 与视觉质控  
> **更新日期**：2026-11-30

---

## 一、研究背景与核心立意

**ICRAFT（*Immunity*, 2025）** 等近期肿瘤免疫扰动整合平台将癌细胞侧与 T 细胞侧免疫 CRISPR 筛选、单细胞图谱及临床免疫治疗队列系统整合，显著推动了“双效靶点”（如 `TNFAIP3`、`PTPN2`、`SOCS1`）的挖掘。然而，在对多套异质免疫 CRISPR 筛选做定量汇总时，常规**跨场景全局共识排序方法**——如跨场景等权均值（`Global_Immune_Avg`）、跨筛选中位数百分位秩（`Global_Median_Rank`）或经典顺序统计量秩聚合（`Standard_Kolde_RRA`；注：本研究以这三类标准全局统计聚合基线作为定量对比对象，不将 ICRAFT 平台本身作为直接打擂基线）——默认寻找跨实验一致的“通用靶点”，难以显式应对肿瘤免疫转化中的两类关键风险：**靶点效应的特定免疫微环境反转（Context-Reversal）**与**友军免疫细胞及多药理学脱靶毒性（Friendly-Fire & Polypharmacology Risk）**：

1. **同一基因换个微环境可能失效甚至 180° 符号反转**：在体外 CTL 共培养、CAR-T 共培养、IFN-γ/TNF-α 细胞因子压力、体内 NK 完整免疫治疗等不同微环境下，靶点排序高度分化；跨场景全局平均既会埋没只在特定微环境下显著增敏的**“偏科神靶（Hidden Context-Specific Gems）”**，也会使单边极值秩聚合（如 RRA）把强反转轴基因误推入高优推荐列表。
2. **单基因杀癌 ≠ 联合用药安全**：许多在癌细胞筛选中表现突出且已有 FDA 获批药的靶点，在原代人 CD8+/CD4+ T 细胞中敲除会严重损害效应功能，构成**“靶向误伤地雷（On-Target Friendly-Fire Mines）”**；同时部分单基因敲除虽对 T 细胞安全，但其现有临床抑制剂连带抑制广谱必死亚基/同源酶，构成**泛复合物脱靶风险**。
3. **CNV 的重新定位**：基于前期留出验证结论（整臂 CNV 相对 RNA 不具备全局选靶增量），本项目不再把 CNV 当作全局排序主角，而是将其准确归位为**多维肿瘤环境/分子开关池中的局部机制特征与上游免疫状态重塑因子**（如 `Chr18q 缺失 → VPS4A`、`del_9p21_3 → EMT/间质富集`）。

### 整体四层研究架构

```text
【第 1 层：真实因果扰动层】
125 套公开免疫 CRISPR 筛选 (正对照质控锁定 63 套全基因组双向核心集 + 3 项外部靶向研究/15 筛选臂 + NK 清除机制面板)
  + DepMap 26Q3 2D 内源 (1,361 株系 × 18,434 基因) + 类器官 3D 内源 (18,159 基因) + CTRP 药敏 (822 株系 × 544 药)
                                       │
                                       ▼  模块一 (scripts/05_module1_context_atlas.py) -> Figure 1 & 2
【分场景扰动成绩单（Context-Stratified Atlas，19,450 基因）】
量化跨场景分化与 13.1% 符号反转率 → 识别 360 个 T 细胞安全“偏科神靶”、224 个“双效靶点”、127 个“误伤地雷”
                                       │
                                       ▼  模块二 (scripts/06_module2_switches_and_benchmark.py) -> Figure 3A–E
【零泄露外部打擂台（LOMO + 全场景严格跨研究 LOSO）& 控混杂分子开关挖掘】
28 模型零泄露 LOMO + 30 模型/10 实验室/5 场景严格跨研究 LOSO (与全局均值跨研究持平；自动识别并规避 MHC-I/IFN 反转轴反噬)
  + 3 项独立外部靶向验证研究 / 7 个评测组 (Frangieh / Ramos / Martin) + 1,118 株系 70/30 留出控混杂开关 (306 条，92.5% 同向)
                                       │
                                       ▼  模块三 (scripts/07_module3_sc_patient_matching.py) -> Figure 4
【第 2 层：自动化逐患者单细胞“三道安检”配对引擎】
SKCM_GSE115978 (32 例恶性+CD8+T) + SKCM_GSE120575 (16,173 免疫细胞含 ICB 疗效) + CRC_GSE132465 (23 例结直肠癌)
① 覆盖度感知检出安检  ② 微环境前提匹配  ③ 真人 TIL 误伤/耗竭 T 细胞验证
                                       │
                                       ▼  模块四 (scripts/08_module4_clinical_icb_validation.py) -> Figure 5 & 6
【第 3 & 4 层：多队列单药 ICB 可测性/一致性检查 + 一级药理机制风险分层】
5 套真实临床单药 ICB 队列 (IMvigor210 / Braun_2020 / Liu_2019 / Riaz_2017 / Hugo_2016；775 疗效 / 807 总生存)
  + ChEMBL 一级直接抑制剂 / CTRP 药敏审计 → 单药基线消融 + 靶标可测性与病理 IHC 一致性检查 + 多药理学脱靶避坑分级
```

---

## 二、四层标准化数据清单与质控口径

原始只读数据存放于 `data_raw/`（严禁手工修改），全部标准化落盘数据位于 `data_processed/`：

| 数据层 | 本地目录 (`data_processed/`) | 核心内容与规模 | 关键质控口径 |
|---|---|---|---|
| **Layer 1**<br>扰动实验层 | `layer1_crispr/`<br>`layer1_crispr/module1_atlas/`<br>`layer1_crispr/module2_benchmark/` | **125 套**公开免疫 CRISPR 筛选（含人源与鼠源 BioGRID ORCS 2.0.18 + Hagel/Larson/Wang CAR-T + Lawson/Zhang CTL + Dubrot/Feng 体内 + Pech/Sheffer/Freeman/Zhang NK + Schmidt/Carnevale/Shifrut 原代人 T + Frangieh/Ramos/Martin 外部验证面板）+ DepMap 26Q3 2D（1,361×18,434）+ 类器官 3D（18,159 基因）+ DepMap 24Q4 多组学（RNA/突变/36 臂 CNV/Ploidy/WGD/CIN）+ CTRP 药敏（822×544） | 经正对照（`B2M`/`IFNGR1`/`JAK1`、`PTPN2`/`ADAR`/`TRAF2`、`CD3E`/`ZAP70`/`CBLB`/`RASA2`）逐一审计：**剔除 34 套无符号/单向分值筛选、5 套小文库及 1 套 BV-2 小胶质细胞 FACS 筛选**；修复人源 ORCS `Zhang 2022` 欧式小数点 ×10,000 格式错位；锁定 **63 套全基因组双向核心筛选**（癌细胞 52 套 + 免疫细胞 11 套）以及来自 **3 项独立外部研究的靶向验证面板**（`Frangieh 2021` / `Ramos 2023` / `Martin 2021`，共 15 个原始筛选臂、汇总为 7 个外部评测组）；癌细胞侧与免疫细胞侧严格分离；聚合后单场景二次 **Unit-MAD Z 标准化**（中位数=0，稳健 SD=1.0）。 |
| **Layer 2**<br>患者单细胞层 | `layer2_single_cell/` | `SKCM_GSE115978.h5ad`（7,186 细胞，32 例黑色素瘤含恶性+CD8+ T，治疗前/ICB 耐药后）；<br>`SKCM_GSE120575.h5ad`（16,173 免疫细胞，32 例抗 PD-1/CTLA-4 含 `Responder`/`Non-responder` 及 `CD8Tem`/`CD8Tex`/`NK`）；<br>`CRC_GSE132465`（23 例结直肠癌 47,285 细胞，含 CMS 分型） | 严格区分测序低覆盖/恶性细胞不足（$N_{\text{mal}} < 15$ 标为 `Insufficient_Data`）与真实低表达；患者级伪批量（pseudobulk）统计检验杜绝单细胞伪重复膨胀。 |
| **Layer 3**<br>临床 ICB 层 | `layer3_clinical_icb/` | `IMvigor210`（尿路上皮癌抗 PD-L1，n=348，含病理 `inflamed`/`excluded`/`desert`）；<br>`Braun_2020`（透明细胞肾癌抗 PD-1，n=311，含 `del_9p21_3`）；<br>`Liu_2019`（黑色素瘤，n=121）；<br>`Riaz_2017`（黑色素瘤，n=109 [51 Pre/58 On]）；<br>`Hugo_2016`（黑色素瘤，n=28）；<br>`Gide_2019`（n=91） | 主分析严格限定**基线治疗前样本**（1 人 1 样本，775 例疗效、807 例总生存 OS）；队列内按基因 Z-score 标准化消除平台批次；跨队列合并采用**按队列分层的 Cox 比例风险模型（Stratified Cox）**；**所有 CRISPR 基因集与权重完全冻结自模块一，零临床结局拟合**。 |
| **Layer 4**<br>药物转化层 | `layer4_drugs/` | `gene_druggability_master.csv`（DGIdb 全基因组基因-药物映射、FDA 获批标志、临床可干预分类）+ `dgidb_interactions_clean.parquet` + CTRP/ChEMBL33/CIViC | 精确区分 **FDA 获批药（Approved Rx）** 与在研工具配体（Investigational），并做 CTRP 药敏-CRISPR 相关性交叉印证。 |

---

## 三、四大模块核心结果总览

### 模块一（Figure 1 – Figure 2）：分场景成绩单、偏科神靶与误伤地雷
* **跨微环境高度分化与 13.1% 反转率（Fig 1A–B）**：2D 与 3D 癌细胞内源依赖相关性高达 $\rho=0.89$，但跨 **CAR-T、CTL、NK、IFN-γ、TNF-α、InVivo_ICB** 六大免疫微环境两两相关性多在 $-0.04 \sim +0.12$；在 19,450 个统一评估基因中，4,830 个免疫活跃调控基因（24.8%）有 **631 个（13.1%）** 跨微环境发生正负符号反转（强反转 $\lvert Z \rvert \ge 2.5$ 共 258 个）。
* **因果实锤的微环境反转（Fig 1B, 2C）**：`B2M`/`TAP1`/`TAP2`/`TAPBP`/`IFNGR1`/`JAK1`/`STAT1` 在体外 CTL 中呈极端耐药（$Z=+15.0$），而在 **NK 共培养（$Z=-3.1 \sim -6.4$）** 与 NK 细胞完整的**体内 ICB（$Z=-9.3 \sim -14.5$）** 中 180° 反转为极强增敏；Dubrot 2022 的抗 NK1.1 / 抗 AsialoGM1 清除对照实验直接证明去除 NK 细胞后该增敏效应消失。
* **360 个 T 细胞安全“偏科神靶”（Fig 1C–D）**：全部在跨场景全局平均榜（`Global_Immune_Avg`）中排在 Top 300 之外，其中 **65 个已有 FDA 获批药**：
  * **CAR-T 专属（16 个）**：`RBM10`（$Z=-5.18$）、`SLC7A5`（$Z=-4.67$，全局 `#370`，2 个获批药，在纳入 Wang 2021 后依然稳居前列）、`RFWD2` 等；
  * **CTL 专属（88 个）**：`ATP13A1`（$Z=-8.40$）、`GAL3ST2`、`USP18`、`GPAA1`（全局 `#14,254`）；
  * **IFN-γ / TNF-α / InVivo 专属**：`TRIM32`、`UBL4A`、`DOT1L`（$Z=-9.55$，全局 `#7,706`）、`DEGS1`、`TAPBP`/`B2M` 等。
* **双效神靶与误伤地雷对照（Fig 2A–B, 2D）**：
  * **224 个双效安全靶点（39 个已有 FDA 获批药）**：包括 `NFKB2`、`CAD`、`RNF40`、`EIF3K`、`GIGYF2`、`GFPT1`/`GNPNAT1`、`TRAF2`、`NCSTN` 等；
  * **127 个误伤地雷（90 个非 2D 广谱必死基因）**：如 `TRAF6`（T 细胞 IFN-γ `-13.86`）、`MAP3K7/TAK1`（`-11.54`）、`JAK1`（`-9.85`，14 个获批药）、`MEN1`（`-6.87`，6 个获批药）、`IKBKG`/`RELA`。**误伤地雷的现有药物覆盖率在各类靶点中最高**，警示临床盲目联合用药的高风险。
* **CTRP 药敏交叉印证**：458 对基因-药物中检出 **51 对显著一致配对**（$\rho \le -0.15, \text{FDR}<0.05$），免疫相关头号配对为铁死亡靶点 **`GPX4 ↔ 1S,3R-RSL-3`**（$\rho=-0.500$）及双效靶点 **`NCSTN ↔ RO4929097`**（$\rho=-0.211$）。

### 模块二（Figure 3A–E）：零泄露跨模型 & 全场景跨研究 LOSO 基准测试与控混杂分子开关
* **方法学与基准公平性升级（无稻草人基线 + 全量双尾检验）**：
  * 对每套筛选做无监督 DepMap 2D 内源必死残差校正（`resid_intrinsic`，共校正 8/39 臂），并在可成药非广谱必死基因池（`DepMap 2D Chronos > -0.6`）上同口径评测。
  * 采用无测试窥视的**研究数自适应经验贝叶斯收缩权重**（$K_{\text{eff}} = n_{\text{studies}} + 0.5(n_{\text{arms}} - n_{\text{studies}}),\ w = \frac{K_{\text{eff}}}{K_{\text{eff}} + 2}$）。
  * **全部采用学界标准全局基线（废除自搭几何平均代理）**：同时对比 ① 跨微环境等权均值 **`Global_Immune_Avg`**、② 抗异常值的跨筛选中位数百分位秩 **`Global_Median_Rank`**、③ 原版 **Kolde Beta 顺序统计量精确秩聚合 `Standard_Kolde_RRA`**（Kolde et al., *Bioinformatics* 2012）。**所有配对检验一律采用双尾 Wilcoxon（two-sided）**，同步报告模型级（$n=30$）与独立研究级（$n=10$）全部指标（含 AUPRC）。
* **28 个未见过肿瘤模型留一评测（LOMO，跨场景同细胞系全清零，Fig 3A–B）**：
  * **`Context_Adaptive_EB`** 取得 Top-50 命中率 **32.79%**（富集 **9.96×**）、杀伤均值 **$-1.7335$**、AUPRC **0.0971**；
  * 双尾 Wilcoxon 在净杀伤上显著优于 `Global_Immune_Avg`（$\Delta Z=-0.244$，21/28 胜，$p=0.020$）、`Global_Median_Rank`（$\Delta Z=-0.558$，22/28 胜，$p=1.53\times 10^{-4}$；命中率 +6.21 pp，$p=0.0025$）与 `Standard_Kolde_RRA`（$\Delta Z=-0.834$，18/28 胜，$p=0.0061$），并大幅超越 `DepMap 2D` / `Pure RNA` / `Pure CNV`（均 $p<10^{-5}$）。
* **30 模型 / 10 实验室 / 5 场景严格跨研究留出（Strict LOSO，Fig 3E）：Bias–Variance 边界与反向耐药风控**：
  * **与公平线性基线 `Global_Immune_Avg` 的跨实验室持平（Bias–Variance Trade-off）**：当整座测试实验室清零后，单个微环境仅剩 1–3 篇训练研究；在模型级（$n=30$）上 `Context_Adaptive_EB_LOSO` 净杀伤小幅占优（$-0.840$ vs $-0.590$, two-sided $p=0.031$），但在消除实验室伪重复的**独立研究级（$n=10$ 研究）双尾检验下两者整体持平**（4/10 研究胜，$p=0.85$；命中率 19.4% vs 19.3%，$p=0.48$；AUPRC 0.062 vs 0.062，$p=0.43$），如实揭示稀疏独立研究数下跨实验室批次方差对单情境估计的限制。
  * **相对中位数秩与原版 `Standard_Kolde_RRA` 显著抑制灾难性反向耐药推荐（Backfire Rate，$Z \ge +2.0$）**：
    * 原版 `Standard_Kolde_RRA` 因单边极小秩统计量主导，虽获得较高的模型级命中率（24.0%, $p=0.0014$）与 AUPRC（0.068 vs 0.062，模型级 $p=0.0071$，研究级 $p=0.131$），但将强微环境反转基因推入 Top 50，导致**跨研究强反向耐药率高达 10.40%**（在 CTL `$+0.61$` 和 IFN-γ `$+0.52$` 跌入净耐药区）；
    * **`Context_Adaptive_EB_LOSO`（反向率 4.07%）**与 **`Context_Matched_LOSO`（3.33%）**在模型级（two-sided $p=1.08\times 10^{-3}$ / $4.47\times 10^{-4}$）及**最严格的独立研究级（$n=10$ 研究：8/10 胜，two-sided $p=0.0098$；7/10 胜，$p=0.0156$）**均显著压低强反向率，且在 30 模型双尾检验下亦显著优于稳健 `Global_Median_Rank`（净杀伤 $p=0.0020$，反向率 4.07% vs 6.27%, $p=0.033$）。
  * **机制敏感性拆解（去除 14 个经典 MHC-I/IFN 通路基因的两面结论）**：移除 `B2M`/`TAP1`/`TAP2`/`IFNGR1`/`JAK1`/`STAT1` 等 14 个经典基因后（`m2_loso_non_mhc_ifn_sensitivity.csv`）：① `Standard_Kolde_RRA` 强反向率从 **10.40% 骤降至 4.67%**，直接证明全局秩聚合的跨情境反噬主要由 MHC-I/IFN-γ 反转轴驱动；② **硬币的另一面同样关键**：离开这 14 个经典 MHC-I/IFN 基因后，分场景方法不再具备额外优势——强反向率趋于接近（`Context_Adaptive_EB_LOSO` **3.93%** vs `Global_Immune_Avg` **3.60%** vs `Standard_Kolde_RRA` **4.67%**，相对 Kolde 双尾 $p=0.26$，已不显著），而净杀伤上 `Global_Immune_Avg`（**$-0.80$**，命中率 19.87%）和 `Standard_Kolde_RRA`（**$-0.90$**，命中率 22.33%）反而优于 `Context_Adaptive_EB_LOSO`（**$-0.74$**，命中率 17.20%；vs Kolde $p=0.070$，vs Global $p=0.22$）。因此，本框架在跨研究 LOSO 中的实质增益集中于**无需手工先验即可自动识别并规避强情境反转轴（以 MHC-I/IFN-γ 为代表）**，而非在非反转基因池上普遍优于全局聚合。
* **3 项独立外部靶向验证研究（共 7 个评测组，绝不入训练）**：在 `Frangieh 2021`、`Ramos 2023` 与 `Martin 2021` 构成的 7 个外部评测组（`m2_external_human_frangieh_benchmark.csv`）中，按推荐靶点均值 $Z$（越负越好）计，`Context_Adaptive_EB` 在 **6/7 组数值上低于（优于）`Standard_Kolde_RRA`**（命中率在 5/7 组更高、1 组持平、1 组更低），但表现存在明确场景边界，并非全面净增敏：
  * **占优或减损组**：`Frangieh_Human_TIL_4to1`（$-0.08$ [20% 命中] vs Kolde $+1.34$ [5%] / Global $+0.25$ [5%]）、`Frangieh_Human_IFNg`（$-0.38$ [20%] vs Kolde $+0.37$ [5%] / Global $-0.30$ [20%]）及 `Martin2021_4T1_WTvsSCID`（$-0.47$ [12%] vs Kolde $-0.14$ [10%] / Global $-0.33$ [14%]）；在 `Frangieh_Human_TIL_Mean` 中虽优于 Kolde（$+1.65$, 5%）与 Global（$+0.40$, 0%），但自身均值仍微正（$+0.08$, 15% 命中）。
  * **基线更优或全方法失效组（如实呈现）**：① **`Ramos2023_BALL_CART_InVivo`**：体内环境下 `Standard_Kolde_RRA` 表现最优（**$-1.74$，40.0% 命中**），优于 `Context_Adaptive_EB`（$-1.32$，30.0% 命中）与 `Global_Immune_Avg`（$-1.02$，30.0%）；② **`Ramos2023_BALL_CART_InVitro`**：`Context_Adaptive_EB`（$-0.67$，33.3% 命中）虽规避 Kolde 的正向反噬（$+0.94$，23.3%），但均值杀伤弱于 `Global_Immune_Avg`（**$-1.09$**，23.3%）；③ **`Martin2021_CT26_WTvsSCID`**：**所有方法均为净正值且未命中**（`Context_Adaptive_EB` **$+0.58$ [0% 命中]**、`Global_Immune_Avg` $+0.53$ [0%]、`Standard_Kolde_RRA` $+0.76$ [0%]）。
* **控混杂 22 维分子开关挖掘与样本外复现（Fig 3C–D）**：
  * 1,118 株 DepMap 细胞系按癌种分层切为 **781 发现集（70%） / 337 未见过验证集（30%）**，严格控制**癌种谱系 + Ploidy + WGD** 后发现 **306 条显著开关（BH-FDR < 0.05）**；
  * 在未见过的 337 株留出细胞系上，**283/306（92.5%）方向完全一致**，**167/306（54.6%）独立达 $p<0.05$**（如 `Chr18q 缺失 → VPS4A`、`EMT 间质化 → ITGAV / PTK2`、`IFN 活跃 → ADAR`、`NRAS 突变 → SHOC2`）。

### 模块三（Figure 4）：单细胞逐患者体检配对引擎
* **三道安检自动化体检（`SKCM_GSE115978`，32 例黑色素瘤，1,280 次审计，Fig 4A–B）**：
  * 覆盖度安检自动识别 15 例低恶性细胞样本（628 条 `Insufficient_Data`），杜绝“浅测序误判不表达”。
  * 在 17 例可评估恶性肿瘤（652 条审计）中：**33.3% 有条件支持（217 条）/ 34.7% 微环境不匹配（226 条）/ 32.1% 误伤友军预警（209 条）**，CAR-T 靶点（`SLC7A5`/`SLC3A2`/`VPS4A`）优先匹配冷肿瘤/低 MHC-I 患者，与内源 CTL 靶点形成互补。
* **真人 ICB 免疫细胞与耗竭 T 细胞审计（`SKCM_GSE120575`，16,173 免疫细胞，12 R vs 20 NR，Fig 4C–D）**：
  * 双效靶点 `RNF40`（患者级 nominal $p=0.0134$，预设面板 BH-FDR = $0.121$）与 `TRAF2`（nominal $p=0.0450$，面板 FDR = $0.203$）在抗 PD-1 无效患者 CD8+ T 细胞中呈上调趋势（完整呈现名义 $p$ 与 FDR）。
  * 单看人 CD8+ T 细胞 RNA 检出率无法区分误伤地雷（15.8%）与安全偏科神靶（11.7%，two-sided Mann-Whitney $p=0.219$），证明**必须依赖原代 T 细胞扰动实验做安全性把关**。

### 模块四（Figure 5 – Figure 6）：单药 ICB 基线消融、靶标可测性/一致性检查与 ChEMBL 一级药理风险分层
* **证据边界明确定位（可测性与一致性检查，而非联合用药临床疗效验证）**：
  * 5 套临床队列全部为未联合候选靶向药的**单药 ICB 队列**。消融实验透明表明：单药基线疗效与生存主要由微环境效应就绪度 `Score_TME_Only` 主导（Pooled AUC = `0.5704`, $p=0.0039$），未扰动靶基因表达负担本身不独立预测单药结局（AUC = `0.474`）；同时，**22 个规则入选 ChEMBL 候选靶点的单基因 OS Cox 关联经多重检验校正后 BH-FDR 全部 $> 0.46$**（最小 `0.469`）。因此，本模块严格定位为**靶标转录本可测性（Detectability）、微环境一致性检查与药理脱靶风险分层**，不作为靶点临床疗效验证。
* **零转录组循环论证的可测性与病理 IHC 一致性检查（Fig 6A–B，100% 规则自动入选）**：
  * 完全采用**独立于 RNA 表达的外部客观分组**（`IMvigor210` 病理科免疫组化切片 `inflamed` / `excluded` / `desert` 及 5 队列客观疗效 CR/PR vs SD/PD），对模块一非广谱必死且具 ChEMBL 直接抑制剂的全部候选基因做 **100% 规则自动审计与 BH-FDR 校正**：
  * **样本内表达百分位仅代表“转录本可测性”**：耐药肿瘤内全转录组真实表达百分位（如 `NCSTN` **P96**、`ITGAV` **P96**、`EGLN1` **P87**）仅说明目标基因在患者肿瘤组织中稳定可检出（排除沉默不表达的假阳性；许多管家基因同样在 P90 以上，**高表达百分位本身绝不说明“值得靶向”**）。
  * **已知 IFN 诱导基因作为外部病理分型阳性对照**：`JAK2`、`CD274`（PD-L1）、`PSMB8` 在 `IMvigor210` 病理 IHC `Inflamed` 切片中显著高表达（Kruskal BH-FDR $< 10^{-6}$），符合经典 IFN-γ 诱导基因（ISGs）的已知调控行为，在此作为**外部病理切片分型与转录组微环境状态一致性的阳性对照**。
  * **`NCSTN` 临床差异方向的准确解读**：在 5 队列客观疗效比较中，`NCSTN` 实测 **$\Delta Z_{\text{NR}-\text{R}} = -0.281$（BH-FDR = `0.043`）**，即其在 **ICB 应答者（CR/PR）基线肿瘤中的表达显著高于耐药者（SD/PD）**，并非耐药肿瘤富集基因——该方向与其在模块一 `Cytokine_TNFa` 炎症细胞因子压力下展现增敏效应（$Z=-4.81$）的生物学前提一致，提示若评估 γ-分泌酶抑制剂联合策略，应面向具备细胞因子/免疫效应活性的微环境，而不能将其解读为原发耐药上调靶点。
* **ChEMBL 一级直接药理机制（Primary MoA）与多药理学脱靶风险分层（Fig 6D）**：
  * 严格限定 `ChEMBL` 直接靶点匹配（`gene_claim_name == gene`），彻底清除 `MyCancerGenome` / `Clearity` 等生物标志物错连（如剔除 `MAP2K3 → Cobimetinib`、`PIK3R4 → Copanlisib`、`CFLAR → Cabozantinib` 等假映射），并根据**单药靶基因广度（`drug_target_breadth`）与同药连带必死/误伤靶点**全自动切分为三档：
    1. **高选择性直接抑制剂 + T 细胞安全/双效（`breadth ≤ 6` 且无必死共靶点，8 个）**：`NCSTN → Nirogacestat`（6 靶点 γ-分泌酶复合物，获 CTRP `RO4929097` 药敏显著一致印证；注：临床转录组呈应答者富集 $\Delta Z_{\text{NR}-\text{R}}=-0.281$）、`ITGAV → Abciximab`（3 靶点）、`EGLN1 → Roxadustat`（4 靶点）、`GSK3B → Lithium`（3 靶点）、`JAK2 → Fedratinib`（2 靶点，CTRP 一致）、`CD274 → Atezolizumab`（1 靶点）、`TNF → Golimumab`（1 靶点）、`IFNAR1 → Anifrolumab`（1 靶点）。
    2. **单基因 KO 安全、但现有获批药存在泛复合物/同源必死脱靶风险（`PanComplex_OffTarget_Risk`）**：算法自动捕获 **`PSMB8 → Carfilzomib`**（共抑制 38 个蛋白酶体亚基，直接命中广谱必死 `PSMA1–5`/`PSMB5`，解释临床蛋白酶体抑制剂的 T 细胞毒性）、**`HDAC1/HDAC2 → Vorinostat`**（共抑制必死同源酶 `HDAC3`）、**`NDUFC2/NDUFA4 → Metformin`**（非特异覆盖 51 个线粒体复合物 I 亚基）。
    3. **靶点本身即原代 T 细胞误伤地雷（`On-Target Friendly-Fire Mine`）**：`JAK1 → Filgotinib / Ruxolitinib`（原代 T 细胞 IFN-γ $Z=-9.85$）、`POLE3 → Cytarabine`。

---

## 四、论文主图与核心结果表索引

### 论文主图（均已同时输出 300 DPI `.png` 与矢量 `.pdf`）

| 论文图号 | 文件路径 | 核心内容 |
|---|---|---|
| **Figure 1A–B** | `results/figures/module1/fig1_context_atlas_overview.png` | 11 场景（含 NK）全基因组 Spearman 相关性矩阵 + 经典反转与偏科基因跨微环境热图 |
| **Figure 1C–D** | `results/figures/module1/fig1_hidden_context_gems.png` | 全局平均分 vs 最优单微环境散点图 + 5 大微环境 Top 3 安全偏科神靶棒棒糖图 |
| **Figure 2A–B** | `results/figures/module1/fig2_friendly_fire_quadrant.png` | 癌细胞增敏 vs 原代人 CD8+ T 细胞 IFN-γ 四象限图 + Top 12 双效 vs 误伤地雷热图 |
| **Figure 2C–D** | `results/figures/module1/fig2_nk_flip_and_druggability.png` | Dubrot NK 清除因果反转散点验证 + 各类靶点 FDA 成药率柱状图 |
| **Figure 3A–B** | `results/figures/module2/fig3_external_benchmark.png` | 28 模型零泄露 LOMO 总擂台对比 + 逐模型与 3 项外部研究（全 7 个评测组）配对增益图 |
| **Figure 3C–D** | `results/figures/module2/fig3_activation_switches.png` | 22 维控混杂开关火山图 + 337 株留出细胞系复现图 + CNV-免疫状态重塑热图 |
| **Figure 3E** | `results/figures/module2/fig3_strict_loso_all_contexts.png` | 30 模型 / 10 实验室 / 5 场景全量严格跨研究 LOSO 净杀伤与强反向率对比图 |
| **Figure 4A–B** | `results/figures/module3/fig4_sc_patient_matching.png` | 逐患者×靶点单细胞匹配全景图 + 覆盖度感知三档体检分布与泛癌 CD8 浸润异质性 |
| **Figure 4C–D** | `results/figures/module3/fig4_sc_friendly_fire_icb.png` | 人 CD8+ TIL 各类靶点检出率分布 + GSE120575 免疫亚群与 ICB 响应表达热图 |
| **Figure 5A–C** | `results/figures/module4/fig5_clinical_icb_validation.png` | 5 队列单药 ICB 基线消融 ROC-AUC + 黑色素瘤/尿路上皮生存森林图 + IMvigor210 病理交互 KM 曲线 |
| **Figure 6A–D** | `results/figures/module4/fig6_context_interaction_and_drugs.png` | 775 例单药 ICB 无应答比例 + 规则入选候选靶点可测性与病理 IHC 一致性热图 + Braun 9p21.3 桥梁 + ChEMBL 一级 MoA 药理风险分层 |

### 核心结果表（`results/tables/`）
* **模块一**：`m1_context_scorecard_master.csv`（19,450 基因全量分场景成绩单）、`m1_hidden_context_gems_tcell_safe.csv`（360 偏科神靶）、`m1_dual_benefit_targets.csv`（224 双效靶点）、`m1_friendly_fire_mines.csv`（127 误伤地雷）、`m1_context_flip_genes.csv`（258 强反转基因）、`m1_screen_qc_audit_102.csv`（125 套筛选质控审计）、`m1_ctrp_crispr_crossval.csv`（CTRP 药敏交叉检验）。
* **模块二**：`m2_lomo_paired_stats.csv`（28 模型 LOMO 双尾配对 Wilcoxon 与 Bootstrap CI）、`m2_lomo_benchmark_per_model.csv`、`m2_all_contexts_strict_loso_benchmark.csv`（30 模型 / 10 实验室全场景严格 LOSO）、`m2_all_contexts_loso_paired_stats.csv`（双尾配对检验）、`m2_all_contexts_loso_study_level.csv`（$n=10$ 独立研究级双尾检验）、`m2_loso_non_mhc_ifn_sensitivity.csv`（去除 14 个经典 MHC-I/IFN 基因敏感性分析）、`m2_all_contexts_loso_by_context.csv`、`m2_cart_strict_loso_benchmark.csv`、`m2_screen_intrinsic_deconf_audit.csv`（39 臂 2D 内源污染残差校正审计）、`m2_external_human_frangieh_benchmark.csv`（Frangieh / Ramos / Martin 3 项外部研究共 7 个评测组）、`m2_validated_activation_switches_fdr05.csv`（306 条开关及 30% 留出 92.5% 复现）、`m2_cnv_to_immune_state.csv`。
* **模块三**：`m3_gse115978_patient_target_audit.csv`（1,280 条三道安检逐患者报告）、`m3_gse115978_patient_tme_profiles.csv`、`m3_gse120575_immune_target_audit.csv`（含全量与预设双效面板 BH-FDR）、`m3_gse120575_patient_immune_states.csv`。
* **模块四**：`m4_clinical_benchmark_perf.csv`（5 队列+合并单药基线消融 ROC-AUC 与 Cox HR）、`m4_icb_refractory_targetable_population.csv`（规则入选靶点样本内表达可测性百分位与病理 IHC / 应答方向审计）、`m4_context_stratified_survival_interaction.csv`、`m4_imvigor210_pathologist_tme_validation.csv`、`m4_braun2020_del9p21_bridge.csv`（含双尾 MW 与 BH-FDR）、`m4_master_4layer_drug_roadmap.csv`（ChEMBL 一级抑制型 MoA 分层 + 可测性百分位 + 单基因 OS HR/p/BH-FDR 总表）。

---

## 五、目录结构

```text
context-targets/
├── README.md                                  # 本工程完整说明与论文成果索引
├── LICENSE                                    # MIT 开源协议（代码与自产分析结果）
├── .gitignore                                 # 排除超大原始/中间数据与本地临时文件
├── requirements.txt                           # Python 依赖版本清单
├── docs/
│   ├── LOSO_补充免疫CRISPR数据清单.md           # 独立全基因组免疫 CRISPR 附表核验与避坑清单
│   └── 新方向研究计划_特定肿瘤环境靶点发现.md     # 完整研究规划与概念对照表
├── data_raw/                                  # 【只读，Git 忽略】原始公开数据集（按公开来源下载放入）
│   ├── crispr_depmap\                         # DepMap 26Q3/24Q4 CRISPR + RNA + 突变 + CNV + 签名
│   ├── crispr_organoid\                       # 3D 类器官 CRISPR 依赖数据
│   ├── crispr_immune\                         # 公开人源/鼠源免疫 CRISPR 筛选 + BioGRID ORCS 人/鼠总包 + loso_expansion\
│   ├── drug_perturbation\                     # CTRP 药敏 + DGIdb + ChEMBL33 + CIViC
│   ├── single_cell\                           # GSE115978 / GSE120575 / TISCH2 / GSE132465
│   ├── clinical_icb\                          # IMvigor210 / Braun_2020 / Liu_2019 / Riaz_2017 / Hugo_2016 / Gide_2019
│   └── reference\                             # 基因坐标与历史对照基线
├── data_processed/                            # 【Git 忽略】脚本自动生成的标准化中间矩阵
│   ├── layer1_crispr\                         # 清洗后免疫筛选矩阵 + module1_atlas\ + module2_benchmark\
│   ├── layer2_single_cell\                    # 稀疏 .h5ad 与泛癌患者 TME 汇总
│   ├── layer3_clinical_icb\                   # 6 套标准化临床表与 log2 表达矩阵
│   └── layer4_drugs\                          # DGIdb 标准化基因-药物主表
├── scripts/                                   # 按编号顺序可一键复跑的完整流水线
│   ├── 00_check_env.py                        # 依赖与原始数据就绪检查
│   ├── 01_inventory_all_layers.py             # 四层原始数据自动盘点
│   ├── 02_clean_layer1_crispr.py              # 第 1 层免疫 CRISPR 清洗与标准化
│   ├── 03_clean_layer3_clinical_icb.py        # 第 3 层临床 ICB 队列清洗对齐
│   ├── 04_clean_layer2_sc_and_layer4_drugs.py # 第 2 层单细胞与第 4 层药物库清洗
│   ├── 05_module1_context_atlas.py            # 模块一：分场景成绩单、偏科神靶、误伤地雷 (Fig 1-2)
│   ├── 06_module2_switches_and_benchmark.py   # 模块二：零泄露打擂台与控混杂分子开关 (Fig 3)
│   ├── 07_module3_sc_patient_matching.py      # 模块三：单细胞逐患者三道安检引擎 (Fig 4)
│   └── 08_module4_clinical_icb_validation.py  # 模块四：单药 ICB 可测性/一致性检查与药理分层 (Fig 5-6)
└── results/
    ├── figures\module{1,2,3,4}\               # 全部 11 组论文级主图 (PNG + PDF)
    └── tables\module{1,2,3,4}\                # 全部 30+ 份统计检验与候选靶点结果表
```

---

## 六、环境配置与一键复现指南

### 1. 安装依赖（Python 3.10+ / Anaconda）

```bash
cd context-targets
pip install -r requirements.txt
python scripts/00_check_env.py
```

### 2. 全流程端到端复现（从原始数据到 Figure 1–6）

```bash
# 第一阶段：四层数据盘点与标准化清洗 (输出至 data_processed/)
python scripts/01_inventory_all_layers.py
python scripts/02_clean_layer1_crispr.py
python scripts/03_clean_layer3_clinical_icb.py
python scripts/04_clean_layer2_sc_and_layer4_drugs.py

# 第二阶段：四大分析模块与 Figure 1-6 生成 (输出至 results/)
python scripts/05_module1_context_atlas.py
python scripts/06_module2_switches_and_benchmark.py
python scripts/07_module3_sc_patient_matching.py
python scripts/08_module4_clinical_icb_validation.py
```

### 3. 极速重绘图表模式（无需重算，3–5 秒出图）

四大分析脚本均内置 `--replot` 开关，修改配色、字体或投稿期刊尺寸时可直接复用缓存中间表快速重绘：

```bash
python scripts/05_module1_context_atlas.py --replot
python scripts/06_module2_switches_and_benchmark.py --replot
python scripts/07_module3_sc_patient_matching.py --replot
python scripts/08_module4_clinical_icb_validation.py --replot
```

---

## 七、科学红线、客观局限性与后续扩展

### 必须死守的 4 条防线（已在代码中强制落实）
1. **高表达 ≠ 值得干预 / 不等于安全**：单细胞与临床 RNA 仅用于核查“目标可测性、微环境开关与预后关联”；因果增敏与 T 细胞安全性一律由扰动实验说了算。
2. **零数据泄露（Zero Leakage）**：模块二 LOMO 严格按归一化细胞系主键跨全场景清零；分子开关严格按癌种分层 70/30 留出细胞系复现；模块四临床检验全程冻结模块一基因集与权重、绝不基于临床结局调参。
3. **严格口径隔离**：剔除无符号单向分值；显式区分癌细胞侧 vs T 细胞侧、CRISPRi/KO vs CRISPRa、急性细胞因子 vs 慢性耗竭。
4. **单细胞覆盖度把关**：恶性细胞 $< 15$ 的样本显式标为 `Insufficient_Data`，绝不将测序深度不足误判为基因缺失。

### 坦诚边界（投稿 Discussion 主动说明）
* **跨研究稀疏情境的 Bias–Variance 定位与 MHC-I/IFN 轴归因**：① 在 5 大微环境、10 项独立研究的严格跨研究 LOSO 中，部分场景留一后仅剩 1–2 篇训练研究；在独立研究级（$n=10$）双尾检验下，分场景估计与跨场景等权均值（`Global_Immune_Avg`）整体持平（4/10 胜，$p=0.85$），体现稀疏研究数下跨实验室批次方差的限制。② 分场景框架相对原版 `Standard_Kolde_RRA` 的核心优势在于压低强反向耐药推荐（全基因池反向率 4.07% vs 10.40%，研究级 8/10 胜，two-sided $p=0.0098$）；但敏感性分析（`m2_loso_non_mhc_ifn_sensitivity.csv`）同时表明，**一旦剔除 14 个经典 MHC-I/IFN-γ 通路基因，分场景方法不再具备额外优势**（反向率 3.93% vs `Global_Immune_Avg` 3.60% vs `Standard_Kolde_RRA` 4.67%，对 Kolde $p=0.26$；净杀伤上 `Global_Immune_Avg` $-0.80$ 与 `Standard_Kolde_RRA` $-0.90$ 反而优于 `Context_Adaptive_EB_LOSO` $-0.74$）。因此论文应明确将其定位为**“无需先验手工剔除即可自动识别并规避已知强情境反转轴”**，而非宣称分场景排序在全基因组普遍更优。
* **外部靶向面板的场景异质性边界**：在 3 项外部靶向研究构成的 7 个评测组中，虽然 `Context_Adaptive_EB` 在 6/7 组实测均值 $Z$ 低于 `Standard_Kolde_RRA`，但在体内 NK 完整的 `Ramos2023_BALL_CART_InVivo` 中 `Standard_Kolde_RRA` 最优（$-1.74$, 40% 命中 vs $-1.32$, 30%），在 `Ramos2023_BALL_CART_InVitro` 中 `Global_Immune_Avg` 均值更优（$-1.09$ vs $-0.67$），而在 `Martin2021_CT26` 中所有方法均呈净正值（$+0.53 \sim +0.76$，命中率 0%），提示跨模型遗传背景与体内免疫构成仍会限制外推。
* **临床单药队列仅作可测性与一致性检查，不作疗效验证**：5 套临床队列均为单药 ICB 治疗（无靶向联用组），候选基因的高样本内表达百分位（如 P96）仅证明转录本可检出而非值得靶向，22 个规则入选靶点的单基因 OS 关联经多重校正后 BH-FDR 均 $> 0.46$，且 `NCSTN` 在临床队列中呈应答者表达更高（$\Delta Z_{\text{NR}-\text{R}}=-0.281$, FDR = `0.043`）；真正验证联合用药因果获益仍需前瞻性配对微环境临床前模型或联用临床试验。
* **基因敲除（KO）≠ 小分子抑制剂的药理转化鸿沟**：① CRISPR KO 同时消除蛋白的支架结构与催化功能，对于非酶支架调控因子（如 `TRAF2`、`RNF40`、`CFLAR`），临床转化更适合靶向蛋白降解剂（PROTAC/分子胶）而非传统催化位点抑制剂；② 单一亚基基因敲除对 T 细胞安全并不等价于泛复合物药物安全——如 `PSMB8` 敲除安全，但 `Carfilzomib` 同时抑制 38 个蛋白酶体靶标（含必死亚基 `PSMA1–5`/`PSMB5`），`Vorinostat` 同时抑制必死同源酶 `HDAC3`，均已在模块四被自动标记为 `PanComplex_OffTarget_Risk`，提示临床联合需选用亚基高选择性抑制剂（如选择性 LMP7 抑制剂）。
* **CNV 开关的局部线索定位**：主排序完全由扰动效应构成；`Chr18q 缺失 → VPS4A` 等 CNV 开关目前在 DepMap 2D 留出细胞系中获验证，而患者单细胞模块三尚未推断恶性细胞 `18q` 拷贝状态，`18q/VPS4B` 缺失在 CAR-T 压力下是否带来额外免疫交互增益亦留待更大规模配套测序的 CAR-T 队列验证。
* **小鼠-人类跨物种互补**：CTL、IFN-γ、TNF-α 与体内免疫核心集含小鼠与人类互补模型（已补入人源 Zhang 2022 D10、Wang 2021 GBM、Sheffer 2021 CRC、Pech 2019 K-562），并通过独立外部面板（Frangieh 2021 / Ramos 2023 / Martin 2021）、87 例人源单细胞与 807 例人源临床 ICB 队列完成跨物种闭环验证。
* **透明细胞肾癌（ccRCC）特异性**：`Braun_2020`（n=311）因独特的血管生成与 `9p21.3` 缺失生物学机制，连经典热肿瘤评分在肾癌中亦不呈常规正向，提示临床转化需在“癌种 + 微环境”双层框架下分层应用。

### 可选加分收尾
* 封装轻量化 **Streamlit 本地交互查询工具**（输入任意基因即可一键查询：5 大微环境 Z-score、偏科/双效/误伤标签、控混杂生效开关、单细胞支持率、临床 ICB 风险比及 FDA 获批药物），作为论文开源资源亮点。

---

## 八、开源协议与数据获取说明

* **代码协议**：本仓库分析脚本与自产汇总结果采用 [MIT License](LICENSE) 开源。
* **第三方公开数据**：受限于 GitHub 单文件体积上限与原始数据分发协议，`data_raw/`（约 2.9 GB）与 `data_processed/`（约 418 MB）未随本仓库直接分发；复现全流程时请按第二节数据清单及 `docs/LOSO_补充免疫CRISPR数据清单.md` 从 DepMap、BioGRID ORCS、GEO、ChEMBL/DGIdb 及对应期刊附表获取原始文件，其使用与引用仍须遵循各自原始许可条款。本仓库已直接包含全部发表级主图（`results/figures/`）与核心统计结果表（`results/tables/`），便于直接审阅与核验。
