# 跨研究留出验证所用的免疫 CRISPR 筛选补充清单

本清单记录模块二扩充数据时考虑的研究、附表和纳入条件。下表的研究数为扩充前的记录，候选文献须经原始数据质控后才能纳入。项目实际采用的核心筛选和外部验证面板见[筛选质控表](../results/tables/module1/m1_screen_qc_audit_102.csv)。

新增附表建议存放在 `data_raw/crispr_immune/loso_expansion/`，与原始文件分开归档。清单整理日期为 2026 年 11 月 30 日。

---

## 一、补充数据前的研究覆盖范围

跨研究留出验证（LOSO）要求测试研究独立于训练研究。下表按实验环境列出扩充前的覆盖情况和计划目标。

| 实验环境（`refined_context`） | 原有研究数 | 研究与模型 | 留出限制 | 目标研究数 |
|---|---:|---|---|---:|
| **`CTL_Coculture`** | **1 篇** | Lawson 2020（鼠 6 株：`4T1, B16, CT26, EMT6, MC38, RenCa`） | 仅有一项研究 | **3–4 篇**（含人源+鼠源） |
| **`CAR-T_Coculture`** | **2 篇** | Hagel 2022（人 PDAC `HuP-T3, KP4`）<br>Larson 2022（人 GBM `U87`） | 两项研究的癌种不同 | **5–6 篇**（实体瘤 4 篇 + 血液瘤 2–3 篇） |
| **`InVivo_ICB`** | **1 篇** | Dubrot 2022（鼠 8 株：`B16, CT26, KPC, LLC, MC38, Panc02, Renca, YUMMER`） | 仅有一项研究 | **3–4 篇**（含 ICB 治疗臂 + 体内免疫健全对比） |
| **`InVivo_WT_Immune`** | **1 篇** | Dubrot 2022（同上 8 株 WT vs NSG） | 仅有一项研究 | **4 篇**（新癌种：TNBC/HCC/卵巢癌） |
| **`Cytokine_IFNg` / `TNFa`** | **各 1 篇** | Lawson 2020（仅 `RenCa` 1 株） | 仅有一项研究 | **各 2 篇**（拟补充 Kearney 和 Freeman） |

---

## 二、候选研究及附表

> **全基因组训练集的纳入标准**
>
> 1. 采用覆盖至少 15,000 个基因的 CRISPR 敲除（KO）或抑制（CRISPRi）文库。靶向文库单独评估。
> 2. 有双向、带符号的基因效应量，如 LFC、log2FC、MAGeCK beta 或 Z 值。检查负值比例（参考范围 0.40–0.60）。仅有单向得分、RRA p 值或 FDR 的数据无法判断效应方向。
> 3. 统一效应方向，并按实验环境核对预设阳性对照。保留原对照组定义、效应量来源和质控记录。
> 4. 留出整项研究时，训练集同时排除其他研究中使用相同细胞模型的记录。优先补充已有数据中覆盖较少的癌种与细胞系。

---

### A. CTL 共培养（计划优先补充 3 项研究）

| 优先级 | 研究（第一作者、年份、期刊） | PMID / DOI / 公开入口 | 物种与模型（是否新株系） | 文库与规模 | 附表与核验字段 | 建议保存文件名 |
|---|---|---|---|---|---|---|
| **A1（优先）** | **Vredevoogd et al., 2019, *Cell***<br>*Augmenting Immunotherapy Impact by Lowering Tumor TNF Cytotoxicity Threshold* | PMID: `31303251`<br>DOI: `10.1016/j.cell.2019.06.014`<br>PMC: `PMC6828555` | **人源黑色素瘤 `D10`**（WT 及 `IFNGR1-KO` + MART-1 T 细胞）<br>**补充人源细胞系及全基因组 CTL 数据** | Human Brunello (~19,114 基因) | Cell 官网 Supplemental Information 中的 **Table S1 / S2**（核对 MAGeCK `lfc` / `beta` 全基因表） | `Vredevoogd_2019_Cell_D10_CTL.xlsx` |
| **A2（优先）** | **Kearney et al., 2018, *Science Immunology***<br>*Tumor immune evasion arises through loss of TNF sensitivity* | PMID: `29776993`<br>DOI: `10.1126/sciimmunol.aar3451`<br>附表页: `sciimmunol.aar3451/DC1` | **鼠源 `B16-OVA`、`MC38-OVA`**（OT-I CTL 共培养 + **TNF-α** 压力臂）<br>可补充 `Cytokine_TNFa` 跨研究 LOSO | Mouse GeCKO v2 (~20,000 基因) | Supplementary Data **Table S1–S4**（查找全基因 MAGeCK/LFC 列，同时提取 CTL 臂与 TNF-α 臂） | `Kearney_2018_SciImmunol_CTL_TNF.xlsx` |
| **A3（优先）** | **Hou et al., 2021, *JITC***<br>*Integrating genome-wide CRISPR immune screen with multi-omic clinical data...* | PMID: `33589527`<br>DOI: `10.1136/jitc-2020-001819`<br>PMC: `PMC7887353` | **鼠源 `MC38/gp100`** + Pmel-1 CTL<br>与 Lawson/Kearney 来自不同实验室，附表开放获取 | Mouse 全基因组 KO (~19,000+ 基因) | BMJ/PMC 附表 `jitc-2020-001819.supp*`（核对完整基因级 LFC / beta / Z-score 表） | `Hou_2021_JITC_MC38_CTL.xlsx` |
| **A4（备选）** | **Pan et al., 2018, *Science***<br>*A major chromatin regulator determines resistance of tumor cells to T cell–mediated killing* | PMID: `29301958`<br>DOI: `10.1126/science.aao1710`<br>GEO: `GSE107670` | **鼠源 `B16-F10`** + Pmel-1 / OT-I CTL | Mouse 全基因组 (4 sgRNA/基因) | **先核查**：ORCS 仅收录排名靠前的 174/325 个基因。检查原文 **Table S1/S4** 或 GEO `GSE107670` 是否含全部 ~20,000 基因完整 LFC，若仅报告显著命中则排除 | `Pan_2018_Science_B16_CTL.xlsx` |

---

### B. CAR-T 共培养（计划优先补充 4–5 项研究）

扩充前的实体瘤研究包括 Hagel（胰腺癌）和 Larson（胶质母细胞瘤）。Wang 和 Arenas 提供其他实体瘤候选数据，Singh、Dufva 和 Ramos 则涉及 B 细胞急性淋巴细胞白血病。需分别核对各研究的文库与附表覆盖范围，再判断是否可按实体瘤与血液肿瘤分层。

| 优先级 | 研究（第一作者、年份、期刊） | PMID / DOI / 公开入口 | 物种与模型（实体瘤/血液瘤） | 文库与规模 | 附表与核验字段 | 建议保存文件名 |
|---|---|---|---|---|---|---|
| **B1（优先）** | **Wang et al., 2021, *Cancer Discovery***<br>*CRISPR Screening of CAR T Cells and Cancer Stem Cells Reveals Critical Dependencies...* | PMID: `33328249`<br>DOI: `10.1158/2159-8290.CD-20-1243`<br>PMC: `PMC8406797` | **人源实体瘤 GBM 干细胞 (GSC)** + IL13Rα2 CAR-T<br>**含肿瘤细胞和 CAR-T 细胞两侧的筛选，可评估 T 细胞功能影响** | Human 全基因组 KO | AACR/PMC Supplementary Tables（同时下载肿瘤 GSC 侧与 CAR-T 细胞侧的 MAGeCK/LFC 全基因表） | `Wang_2021_CancerDisc_GBM_CART.xlsx` |
| **B2（优先）** | **Arenas et al., 2021, *Nature Communications***<br>*Acquired cancer cell resistance to T cell bispecific antibodies and CAR T targeting HER2...* | PMID: `33623012`<br>DOI: `10.1038/s41467-021-21445-4` | **人源实体瘤 HER2+ 乳腺癌** + HER2 CAR-T / TCB<br>**补充乳腺癌模型，附表开放获取** | Human 全基因组 KO | Nature Communications **Supplementary Data** Excel（核对 HER2 CAR-T / TCB 筛选完整基因 LFC 表） | `Arenas_2021_NatCommun_HER2_CART.xlsx` |
| **B3（优先）** | **Singh et al., 2020, *Cancer Discovery***<br>*Impaired Death Receptor Signaling in Leukemia Causes Antigen-Independent Resistance...* | PMID: `32001516`<br>DOI: `10.1158/2159-8290.CD-19-0813` | **人源血液瘤 `NALM6` (B-ALL)** + CD19 CAR-T | Human Brunello (~19,114 基因) | AACR Supplementary Table S1/S2（MAGeCK 双向 LFC / Z-score 全基因表） | `Singh_2020_CancerDisc_NALM6_CART.xlsx` |
| **B4（备选核查）** | **Dufva et al., 2020, *Blood***<br>*Integrated drug profiling and CRISPR screening identify essential pathways for CAR T-cell cytotoxicity* | PMID: `32004395`<br>DOI: `10.1182/blood.2019002121` | **人源血液瘤 `NALM6` (B-ALL)** + CD19 CAR-T<br>（注：与 Singh 同用 `NALM6`，LOSO 自动按 `nalm6` 主键隔离，可用于同模型跨实验室一致性质控） | Human GeCKO v2 / 全基因组 | *Blood* Supplemental Table 1（MAGeCK LFC 全基因表） | `Dufva_2020_Blood_NALM6_CART.xlsx` |
| **B5（备选核查）** | **Ramos et al., 2023, *Nature Communications***<br>*Leukemia-intrinsic determinants of CAR-T response revealed by iterative in vivo genome-wide CRISPR screening* | PMID: `38052854`<br>DOI: `10.1038/s41467-023-43790-2`<br>PMC: `PMC10698189` | **鼠源 B-ALL** + CD19 CAR-T（含体外 + 体内双臂）<br>**开放获取，可用于跨物种的 CAR-T 比较** | Mouse 全基因组 KO | Nature Communications **Supplementary Data 1**（MAGeCK LFC/FDR 全基因表） | `Ramos_2023_NatCommun_BALL_CART.xlsx` |

---

### C. 体内免疫与免疫检查点阻断治疗（计划优先补充 4 项研究）

体内筛选所用文库的覆盖范围差异较大。Manguso、Ishizuka、Griffin、Wang 和 Dervovic 等研究使用了覆盖 573–4,787 个基因的靶向文库。下表列出的候选研究用于补充三阴性乳腺癌、肝癌和卵巢癌等模型。纳入训练集时应核对实际可用的基因效应表。

| 优先级 | 研究（第一作者、年份、期刊） | PMID / DOI / 公开入口 | 物种与模型（新癌种/治疗臂） | 文库与规模 | 附表与核验字段 | 建议保存文件名 |
|---|---|---|---|---|---|---|
| **C1（优先）** | **Oh et al., 2024, *Molecular Cancer***<br>*Genome-wide CRISPR screening identifies tyrosylprotein sulfotransferase-2 as a target for augmenting anti-PD1 efficacy* | PMID: `39095793`<br>DOI: `10.1186/s12943-024-02068-x`<br>PMC: `PMC11295332` | **人源 TNBC `MDA-MB-231`**（人源化 NSG 小鼠 + **anti-PD-1**）<br>**含人源模型和抗 PD-1 实验臂，附表开放获取** | Human GeCKO v2 (~19,050 基因) | PMC11295332 Additional files（检查是否含全部 ~19k 基因双向 LFC。若仅有显著命中，应核对文中 GEO 计数表） | `Oh_2024_MolCancer_MDAMB231_InVivoPD1.xlsx` |
| **C2（优先）** | **Feng et al., 2024, *PNAS***<br>*In vivo CRISPR screens identify Mga as an immunotherapy target in triple-negative breast cancer* | PMID: `39298484`<br>DOI: `10.1073/pnas.2406325121`<br>PMC: `PMC11441491`<br>GEO: `GSE249759` | **鼠源 `EMT6` (TNBC，Dubrot 研究未涵盖该模型) + `MC38`**（体内免疫健全 vs 免疫缺陷/对照） | Mouse **mTKO 全基因组（19,069 基因，94,528 sgRNA）** | PNAS `/DCSupplemental` Dataset S1–S3 或 GEO `GSE249759`（提取基因级双向 LFC/Z/beta） | `Feng_2024_PNAS_EMT6_MC38_InVivo.xlsx` |
| **C3（优先）** | **Yang / ADCY7 Study, 2024, *Gut***<br>*Nuclear translocation of plasma membrane protein ADCY7 potentiates T cell-mediated antitumour immunity in HCC* | PMID: `39349007`<br>DOI: `10.1136/gutjnl-2024-332902` | **鼠源肝癌 `Hepa1-6`**（WT vs `Rag1-/-` vs `NSG`）<br>**补充肝癌模型，与现有模型无重叠** | Mouse **GeCKO v2（20,611 基因）** | *Gut* online supplemental file 2（**MAGeCKFlute $\beta$-score**，可保留双向效应） | `Gut_2024_ADCY7_Hepa16_InVivo.xlsx` |
| **C4（优先）** | **Zorea et al., 2023, *JECCR***<br>*TRAF3 suppression encourages B cell recruitment and prolongs survival... ovarian cancer* | PMID: `37121997`<br>DOI: `10.1186/s13046-023-02680-7`<br>PMC: `PMC10150478` | **鼠源卵巢癌 `ID8` (`ITB1`, BRCA1/TP53-KO)**（WT vs `NSG`）<br>**补充卵巢癌模型，附表开放获取** | Mouse **Brie 全基因组（~19,674 基因）** | PMC10150478 Additional files（提取 WT vs NSG 完整基因级 LFC / MAGeCK 表） | `Zorea_2023_JECCR_ID8_InVivo.xlsx` |

> **体内筛选的分层。** Dubrot 2022 在相同模型中设置了 ICB 治疗和免疫状态对照。纳入其他研究后，应按实际对照关系分别评估以下两类问题。
>
> 1. `InVivo_ICB` 比较含 ICB 治疗的实验臂。候选数据包括 Dubrot 和 Oh 2024。Wang 2021 的 4T1 靶向面板可用于独立评估。
> 2. `InVivo_Immune` 比较较广义的体内免疫效应。规划范围包括 Dubrot、Feng、Gut 2024、Zorea 和 Oh，预计涉及 5 项研究、12 个模型和 6 个癌种，实际纳入范围取决于质控结果。

---

### D. 补充资源与独立验证面板

| 编号 | 资源名称 | 获取地址 / PMID | 价值说明 | 建议保存位置 |
|---|---|---|---|---|
| **D1（优先）** | BioGRID ORCS 2.0.18 人源筛选数据包 | [归档下载（约 718 MB）](https://downloads.thebiogrid.org/File/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.18/BIOGRID-ORCS-ALL-homo_sapiens-2.0.18.screens.tar.gz) | 核对已标准化的人源免疫筛选。根据效应方向与阳性对照识别符合条件的记录。 | `data_raw/crispr_immune/BIOGRID-ORCS-ALL-homo_sapiens-2.0.18.screens.tar.gz` |
| **D2（IFN-γ 筛选）** | Freeman 等，2019，*Cell Reports*（B16、IFN-γ 和 NK） | PMID `31509742`，DOI `10.1016/j.celrep.2019.08.017` | 鼠源 ORCS 数据覆盖 20,568 个基因，仅提供无符号得分。若原文附表含双向效应量，可与 Lawson 的 RenCa 数据进行跨研究比较。 | `loso_expansion/Freeman_2019_CellRep_B16_IFNg_NK.xlsx` |
| **D3（体内 ICB 面板）** | Wang 等，2021，*Cell*（4T1，MusCK 靶向文库） | PMID `34582788`，DOI `10.1016/j.cell.2021.08.007` | Table S2 包含 4,787 个基因在体内抗 PD-1 筛选中的双向效应量，拟作为独立靶向验证面板。 | `loso_expansion/Wang_2021_Cell_4T1_MusCK_TableS2.xlsx` |

---

## 三、单独处理或排除的数据

以下研究的公开结果在文库范围、效应方向或扰动机制上与全基因组训练集的纳入标准不同。表中列出具体原因和建议用途。

| 研究 | PMID | 原因 | 建议用途 |
|---|---|---|---|
| **Manguso et al., *Nature* 2017** (B16 ICB) | `28723893` | 自定义靶向文库（仅 **2,368 基因**），非全基因组。且 ORCS 仅存无符号 STARS score | 作为候选靶向验证面板，独立于训练集 |
| **Ishizuka et al., *Nature* 2019** (B16 ADAR1) | `30559380` | 采用相同的 **2,368 基因**靶向子库 | 同上 |
| **Griffin et al., *Nature* 2021** (B16/LLC SETDB1) | `33953401` | 表观遗传靶向子库（仅 **936 基因**）。且 ORCS 仅存无符号 STARS score | 同上 |
| **Dervovic et al., *Nat Commun* 2023** (肺癌 Serpinb9) | `37258521` | 免疫溶细胞相关靶向子库（仅 **573 基因**） | 排除 |
| **Wang et al., *Cell* 2021** (4T1 Cop1) | `34582788` | MusCK 半全基因组靶向库（**~4,787 基因**） | **独立验证**：归入 `TARGETED_VALIDATION_PANEL`，作为外部 4,787 基因体内 ICB 独立验证面板（见 D3） |
| **Joung et al., *Nat Commun* 2022** (BCL2/B3GNT2) | `35338165` | **CRISPRa 过表达激活筛选**（Gain-of-function），与敲除方向与机制不同 | 按 CRISPRa 单独分析 |
| **Patel et al., *Nature* 2017** (Mel624 2CT) | `28783722` | 本地已核实 `MOESM3` 仅 554 基因单向分值，`MOESM4` 为 RNA-seq | 维持 `EXCLUDE_UNSIGNED_OR_ONESIDED` |

> **补充 NK 细胞数据。** Sheffer 2021 的附表 `data_raw/crispr_immune/human_studies/Sheffer_2021_NK_NatGenet_MOESM3.xlsx` 含 HT29、SW620、HCT15 三株人源结直肠癌细胞的全基因组 NK 筛选结果，可用于与 CTL 筛选比较。

---

## 四、文件整理与分析顺序

先核对已有数据，再针对覆盖不足的实验环境补充独立研究。文中 A1–D3 对应上表条目。

### 建议的核查次序

1. 检查 D1 的人源 ORCS 数据包，记录已有的双向全基因组结果。
2. 核对 A1–A3 的 CTL 和 TNF-α 筛选附表，确认各环境的独立研究数。
3. 核对 B1–B3 的 CAR-T 筛选，分别记录实体瘤、血液肿瘤及使用同一细胞模型的研究。
4. 核对 C1–C4 的体内实验，对 ICB 治疗与免疫状态比较分别建表。

### 数据接入与分析

1. 将研究附表放入 `data_raw/crispr_immune/loso_expansion/`，将 D1 数据包放入 `data_raw/crispr_immune/`。
2. 按 `scripts/02_clean_layer1_crispr.py` 的输入格式整理基因名、物种映射、效应方向及标准化分数。新增文件格式需要相应的解析逻辑。
3. 由 `scripts/06_module2_switches_and_benchmark.py` 执行按研究和模型留出的分析。至少有两项独立研究的环境才具备跨研究留出的基本条件。靶向验证面板单独记录。
4. 输入发生变化后，按顺序运行数据清洗、效应图谱和排序评估。若需更新患者匹配或临床结果，再运行相应下游模块。
