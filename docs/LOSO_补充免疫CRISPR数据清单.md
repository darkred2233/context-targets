# 跨独立研究 LOSO 补齐：全基因组免疫 CRISPR 附表补充下载清单

> **目标**：补齐 **模块二（Figure 3）** 中 `CTL_Coculture`、`CAR-T_Coculture`、`InVivo_ICB / InVivo_WT_Immune`（及顺带补齐 `Cytokine_IFNg` / `Cytokine_TNFa`）的**跨独立实验室 Leave-One-Study-Out（LOSO）**验证短板，排除“单研究依赖 / 同实验室批次效应”的潜在质疑。  
> **建议存放目录**：`data_raw/crispr_immune/loso_expansion/`（保持原有 `data_raw\` 文件只读不动，新增文件独立归档，便于 `02_clean_layer1_crispr.py` 增量解析）。  
> **核验日期**：2026-11-30

---

## 一、现状盘点与缺口诊断（基于 `m1_screen_qc_audit_102.csv`）

当前进入 `CORE_GENOMEWIDE` 癌细胞侧的核心全基因组双向筛选现状如下：

| 微环境场景 (`refined_context`) | 现有独立研究数 | 现有研究与模型 | 当前 LOSO 状态 | 目标补齐后研究数 |
|---|---:|---|---|---:|
| **`CTL_Coculture`** | **1 篇** | Lawson 2020（鼠 6 株：`4T1, B16, CT26, EMT6, MC38, RenCa`） | ❌ 无法做跨研究 LOSO | **3–4 篇**（含人源+鼠源） |
| **`CAR-T_Coculture`** | **2 篇** | Hagel 2022（人 PDAC `HuP-T3, KP4`）<br>Larson 2022（人 GBM `U87`） | ⚠️ 仅 2 篇异癌种，已反超 ICRAFT 但与全局均值打平 | **5–6 篇**（实体瘤 4 篇 + 血液瘤 2–3 篇） |
| **`InVivo_ICB`** | **1 篇** | Dubrot 2022（鼠 8 株：`B16, CT26, KPC, LLC, MC38, Panc02, Renca, YUMMER`） | ❌ 无法做跨研究 LOSO | **3–4 篇**（含 ICB 治疗臂 + 体内免疫健全对比） |
| **`InVivo_WT_Immune`** | **1 篇** | Dubrot 2022（同上 8 株 WT vs NSG） | ❌ 无法做跨研究 LOSO | **4 篇**（新癌种：TNBC/HCC/卵巢癌） |
| **`Cytokine_IFNg` / `TNFa`** | **各 1 篇** | Lawson 2020（仅 `RenCa` 1 株） | ❌ 无法做跨研究 LOSO | **各 2 篇**（顺带从 Kearney/Freeman 补齐） |

---

## 二、优先下载的核心清单（共 10 篇独立全基因组 + 1 个官方总包）

> **入库硬门槛（下载后须逐一核对，缺一不可）**：
> 1. **必须是全基因组敲除（KO/CRISPRi）**：覆盖基因数 $\ge 15,000$（一般 ~18,000–20,600），绝不将靶向子库混入全基因组 LOSO；
> 2. **必须是双向有符号效应量**：含 `LFC` / `log2FC` / `MAGeCK beta` / `Z-score`（负值比例 `frac_neg` 约 `0.40–0.60`），绝不收无符号 `STARS / MAGeCK neg|score / RRA p-value / FDR`；
> 3. **必须通过正对照方向核验**：经 `direction_sign` 对齐后，耐药正对照（`B2M / IFNGR1 / JAK1 / STAT1`）在体外 CTL/IFN-γ 中呈正值、增敏正对照（`PTPN2 / TRAF2 / ADAR / SOCS1`）呈负值；
> 4. **细胞系主键零泄露**：若新研究与现有研究包含同一株系（如 `MC38`、`B16`），`06_module2_switches_and_benchmark.py` 会按 `canonical_model_key` 跨全场景自动清零，同时要求优先纳入**现有库中尚未覆盖的新癌种/新株系**。

---

### 【板块 A】CTL 共培养（`CTL_Coculture`）— 补 3 篇（优先度：P0）

| 优先级 | 研究（一作/年份/期刊） | PMID / DOI / 公开入口 | 物种 & 模型（是否新株系） | 文库与规模 | 目标附表 & 需核验字段 | 建议保存文件名 |
|---|---|---|---|---|---|---|
| **A1 (必下)** | **Vredevoogd et al., 2019, *Cell***<br>*Augmenting Immunotherapy Impact by Lowering Tumor TNF Cytotoxicity Threshold* | PMID: `31303251`<br>DOI: `10.1016/j.cell.2019.06.014`<br>PMC: `PMC6828555` | **人源黑色素瘤 `D10`**（WT 及 `IFNGR1-KO` + MART-1 T 细胞）<br>**✅ 全新株系 + 补齐人源全基因组 CTL** | Human Brunello (~19,114 基因) | Cell 官网 Supplemental Information 中的 **Table S1 / S2**（核对 MAGeCK `lfc` / `beta` 全基因表） | `Vredevoogd_2019_Cell_D10_CTL.xlsx` |
| **A2 (必下)** | **Kearney et al., 2018, *Science Immunology***<br>*Tumor immune evasion arises through loss of TNF sensitivity* | PMID: `29776993`<br>DOI: `10.1126/sciimmunol.aar3451`<br>附表页: `sciimmunol.aar3451/DC1` | **鼠源 `B16-OVA`、`MC38-OVA`**（OT-I CTL 共培养 + **TNF-α** 压力臂）<br>✅ 顺带补齐 `Cytokine_TNFa` 跨研究 LOSO | Mouse GeCKO v2 (~20,000 基因) | Supplementary Data **Table S1–S4**（找全基因 MAGeCK/LFC 列，同时提取 CTL 臂与 TNF-α 臂） | `Kearney_2018_SciImmunol_CTL_TNF.xlsx` |
| **A3 (必下)** | **Hou et al., 2021, *JITC***<br>*Integrating genome-wide CRISPR immune screen with multi-omic clinical data...* | PMID: `33589527`<br>DOI: `10.1136/jitc-2020-001819`<br>PMC: `PMC7887353` | **鼠源 `MC38/gp100`** + Pmel-1 CTL<br>✅ 与 Lawson/Kearney 完全独立实验室（OA 期刊直下） | Mouse 全基因组 KO (~19,000+ 基因) | BMJ/PMC 附表 `jitc-2020-001819.supp*`（核对完整基因级 LFC / beta / Z-score 表） | `Hou_2021_JITC_MC38_CTL.xlsx` |
| **A4 (备选核查)** | **Pan et al., 2018, *Science***<br>*A major chromatin regulator determines resistance of tumor cells to T cell–mediated killing* | PMID: `29301958`<br>DOI: `10.1126/science.aao1710`<br>GEO: `GSE107670` | **鼠源 `B16-F10`** + Pmel-1 / OT-I CTL | Mouse 全基因组 (4 sgRNA/基因) | **⚠️ 先核查**：ORCS 仅录了 Top 174/325 基因；检查原文 **Table S1/S4** 或 GEO `GSE107670` 是否含全部 ~20,000 基因完整 LFC，若仅有 Top 命中则跳过 | `Pan_2018_Science_B16_CTL.xlsx` |

---

### 【板块 B】CAR-T 共培养（`CAR-T_Coculture`）— 补 4–5 篇（优先度：P0）

> **策略亮点**：目前 CAR-T 仅 2 篇实体瘤（Hagel PDAC + Larson GBM）。补入 **Wang 2021 (GBM)** 与 **Arenas 2021 (HER2+ 乳腺癌)** 后，**纯实体瘤 CAR-T 即达 4 篇独立研究**；再补 **Singh 2020 / Dufva 2020 / Ramos 2023**（CD19 B-ALL），既可将 CAR-T 扩充至 6–7 篇，还可在论文中做**实体瘤 vs 血液瘤 CAR-T 亚场景敏感性分析**！

| 优先级 | 研究（一作/年份/期刊） | PMID / DOI / 公开入口 | 物种 & 模型（实体瘤/血液瘤） | 文库与规模 | 目标附表 & 需核验字段 | 建议保存文件名 |
|---|---|---|---|---|---|---|
| **B1 (最优先)** | **Wang et al., 2021, *Cancer Discovery***<br>*CRISPR Screening of CAR T Cells and Cancer Stem Cells Reveals Critical Dependencies...* | PMID: `33328249`<br>DOI: `10.1158/2159-8290.CD-20-1243`<br>PMC: `PMC8406797` | **人源实体瘤 GBM 干细胞 (GSC)** + IL13Rα2 CAR-T<br>**✅ 实体瘤 + 附带 CAR-T 细胞侧全基因组（可反哺友军安全层！）** | Human 全基因组 KO | AACR/PMC Supplementary Tables（同时下载肿瘤 GSC 侧与 CAR-T 细胞侧的 MAGeCK/LFC 全基因表） | `Wang_2021_CancerDisc_GBM_CART.xlsx` |
| **B2 (必下)** | **Arenas et al., 2021, *Nature Communications***<br>*Acquired cancer cell resistance to T cell bispecific antibodies and CAR T targeting HER2...* | PMID: `33623012`<br>DOI: `10.1038/s41467-021-21445-4` | **人源实体瘤 HER2+ 乳腺癌** + HER2 CAR-T / TCB<br>**✅ 新癌种实体瘤 + OA 直下** | Human 全基因组 KO | Nature Communications **Supplementary Data** Excel（核对 HER2 CAR-T / TCB 筛选完整基因 LFC 表） | `Arenas_2021_NatCommun_HER2_CART.xlsx` |
| **B3 (必下)** | **Singh et al., 2020, *Cancer Discovery***<br>*Impaired Death Receptor Signaling in Leukemia Causes Antigen-Independent Resistance...* | PMID: `32001516`<br>DOI: `10.1158/2159-8290.CD-19-0813` | **人源血液瘤 `NALM6` (B-ALL)** + CD19 CAR-T | Human Brunello (~19,114 基因) | AACR Supplementary Table S1/S2（MAGeCK 双向 LFC / Z-score 全基因表） | `Singh_2020_CancerDisc_NALM6_CART.xlsx` |
| **B4 (推荐)** | **Dufva et al., 2020, *Blood***<br>*Integrated drug profiling and CRISPR screening identify essential pathways for CAR T-cell cytotoxicity* | PMID: `32004395`<br>DOI: `10.1182/blood.2019002121` | **人源血液瘤 `NALM6` (B-ALL)** + CD19 CAR-T<br>（注：与 Singh 同用 `NALM6`，LOSO 自动按 `nalm6` 主键隔离，可用于同模型跨实验室一致性质控） | Human GeCKO v2 / 全基因组 | *Blood* Supplemental Table 1（MAGeCK LFC 全基因表） | `Dufva_2020_Blood_NALM6_CART.xlsx` |
| **B5 (推荐)** | **Ramos et al., 2023, *Nature Communications***<br>*Leukemia-intrinsic determinants of CAR-T response revealed by iterative in vivo genome-wide CRISPR screening* | PMID: `38052854`<br>DOI: `10.1038/s41467-023-43790-2`<br>PMC: `PMC10698189` | **鼠源 B-ALL** + CD19 CAR-T（含体外 + 体内双臂）<br>**✅ OA 直下 + 跨物种 CAR-T 验证** | Mouse 全基因组 KO | Nature Communications **Supplementary Data 1**（MAGeCK LFC/FDR 全基因表） | `Ramos_2023_NatCommun_BALL_CART.xlsx` |

---

### 【板块 C】体内免疫 / ICB（`InVivo_ICB` & `InVivo_WT_Immune`）— 补 4 篇（优先度：P0）

> **领域实情提醒**：体内全基因组 CRISPR 筛选因体内覆盖度瓶颈极难做，因此文献中大量著名体内 ICB 论文（Manguso 2017、Ishizuka 2019、Griffin 2021、Wang 2021、Dervovic 2023）实际使用的是 **573–4,787 基因靶向子库**。下表 4 篇是经逐一核验、**真正达到 ~19,000–20,600 基因全基因组规模**的独立实验室体内筛选，且全部覆盖了 Dubrot 2022 缺失的新癌种（TNBC、肝癌 HCC、卵巢癌）！

| 优先级 | 研究（一作/年份/期刊） | PMID / DOI / 公开入口 | 物种 & 模型（新癌种/治疗臂） | 文库与规模 | 目标附表 & 需核验字段 | 建议保存文件名 |
|---|---|---|---|---|---|---|
| **C1 (最优先)** | **Oh et al., 2024, *Molecular Cancer***<br>*Genome-wide CRISPR screening identifies tyrosylprotein sulfotransferase-2 as a target for augmenting anti-PD1 efficacy* | PMID: `39095793`<br>DOI: `10.1186/s12943-024-02068-x`<br>PMC: `PMC11295332` | **人源 TNBC `MDA-MB-231`**（人源化 NSG 小鼠 + **anti-PD-1**）<br>**✅ 真正含 anti-PD-1 臂 + 人源模型 + OA 直下** | Human GeCKO v2 (~19,050 基因) | PMC11295332 Additional files（检查是否含全部 ~19k 基因双向 LFC；若只有 Top 表则留意文中 GEO 计数表） | `Oh_2024_MolCancer_MDAMB231_InVivoPD1.xlsx` |
| **C2 (必下)** | **Feng et al., 2024, *PNAS***<br>*In vivo CRISPR screens identify Mga as an immunotherapy target in triple-negative breast cancer* | PMID: `39298484`<br>DOI: `10.1073/pnas.2406325121`<br>PMC: `PMC11441491`<br>GEO: `GSE249759` | **鼠源 `EMT6` (TNBC，Dubrot 无此模型!) + `MC38`**（体内免疫健全 vs 免疫缺陷/对照） | Mouse **mTKO 全基因组（19,069 基因，94,528 sgRNA）** | PNAS `/DCSupplemental` Dataset S1–S3 或 GEO `GSE249759`（提取基因级双向 LFC/Z/beta） | `Feng_2024_PNAS_EMT6_MC38_InVivo.xlsx` |
| **C3 (必下)** | **Yang / ADCY7 Study, 2024, *Gut***<br>*Nuclear translocation of plasma membrane protein ADCY7 potentiates T cell-mediated antitumour immunity in HCC* | PMID: `39349007`<br>DOI: `10.1136/gutjnl-2024-332902` | **鼠源肝癌 `Hepa1-6`**（WT vs `Rag1-/-` vs `NSG`）<br>**✅ 新癌种 HCC，零模型重叠** | Mouse **GeCKO v2（20,611 基因）** | *Gut* online supplemental file 2（**MAGeCKFlute $\beta$-score**，天然双向有符号！） | `Gut_2024_ADCY7_Hepa16_InVivo.xlsx` |
| **C4 (必下)** | **Zorea et al., 2023, *JECCR***<br>*TRAF3 suppression encourages B cell recruitment and prolongs survival... ovarian cancer* | PMID: `37121997`<br>DOI: `10.1186/s13046-023-02680-7`<br>PMC: `PMC10150478` | **鼠源卵巢癌 `ID8` (`ITB1`, BRCA1/TP53-KO)**（WT vs `NSG`）<br>**✅ 新癌种卵巢癌，OA 直下** | Mouse **Brie 全基因组（~19,674 基因）** | PMC10150478 Additional files（提取 WT vs NSG 完整基因级 LFC / MAGeCK 表） | `Zorea_2023_JECCR_ID8_InVivo.xlsx` |

> **关于 `InVivo_ICB` vs `InVivo_WT_Immune` 的合并与分层说明**：Dubrot 2022 同时具备 `InVivo_ICB` 与 `InVivo_WT_Immune` 两个严格匹配的臂（且二者在 Dubrot 8 株系内高度相关）。接入 C1–C4 后，我们可以在模块二同时汇报：
> 1. **严格 `InVivo_ICB` LOSO**（Dubrot ICB ↔ Oh 2024 人源化抗 PD-1，及外部面板 Wang 2021 4T1 ICB）；
> 2. **广义体内抗肿瘤免疫 `InVivo_Immune` LOSO**（Dubrot + Feng + Gut 2024 + Zorea 2023 + Oh 2024，共 **5 篇完全独立实验室、横跨 12 个肿瘤模型、6 大癌种**）！

---

### 【板块 D】高性价比“顺手补强包”（1 个总包 + 2 份附表，强烈建议一起下）

| 编号 | 资源名称 | 获取地址 / PMID | 价值说明 | 建议保存位置 |
|---|---|---|---|---|
| **D1 (强烈推荐)** | **BioGRID ORCS 2.0.18 `homo_sapiens` 官方总包** | [官方直链 (MIT 许可，~718 MB)](https://downloads.thebiogrid.org/File/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.18/BIOGRID-ORCS-ALL-homo_sapiens-2.0.18.screens.tar.gz) | 目前本地仅有 `mus_musculus` 包。下载人源总包后，可直接跑自动索引+正对照质控脚本，一次性扫出 ORCS 已标准化的人源 CTL / CAR-T / IFN-γ / TNF-α / T 细胞双向全基因组筛选（如 Vredevoogd、Dufva、Singh 等可能已直接标准化在内！）。 | `data_raw/crispr_immune/BIOGRID-ORCS-ALL-homo_sapiens-2.0.18.screens.tar.gz` |
| **D2 (顺手补 IFN-γ LOSO)** | **Freeman et al., 2019, *Cell Reports***（B16 + IFN-γ + NK） | PMID: `31509742`<br>DOI: `10.1016/j.celrep.2019.08.017` | 本地鼠源 ORCS 已录了它的 **20,568 基因**，此前仅因 ORCS 存的是无符号 MAGeCK score 被踢。从原文附表拿回双向 LFC 后，即可瞬间补齐 **`Cytokine_IFNg` 跨研究 LOSO**（Lawson RenCa ↔ Freeman B16）！ | `loso_expansion/Freeman_2019_CellRep_B16_IFNg_NK.xlsx` |
| **D3 (外部 ICB 验证面板)** | **Wang et al., 2021, *Cell***（4T1 Cop1，MusCK 4,787 基因） | PMID: `34582788`<br>DOI: `10.1016/j.cell.2021.08.007` | **不进全基因组训练集**，但它的 **Table S2** 含 **4,787 基因的 4T1 体内抗 PD-1 双向 MAGeCK LFC**。可作为继 `Frangieh 2021 (248 基因)` 之后第二个超大规模独立外部验证面板（`TARGETED_VALIDATION_PANEL`），专测 `InVivo_ICB` 跨研究外推！ | `loso_expansion/Wang_2021_Cell_4T1_MusCK_TableS2.xlsx` |

---

## 三、明确避坑黑名单（已核实，严禁混入全基因组 LOSO 训练集）

下述著名免疫 CRISPR 论文在早期备忘或文献综述中常被提及，但经逐一核验**不符合本课题全基因组双向 KO 口径**，切勿直接下载混算：

| 论文 | PMID | 剔除原因（已核实） | 正确处理方式 |
|---|---|---|---|
| **Manguso et al., *Nature* 2017** (B16 ICB) | `28723893` | 自定义靶向文库（仅 **2,368 基因**），非全基因组；且 ORCS 仅存无符号 STARS score | 仅可作为可选靶向验证面板，绝不混入全基因组训练集 |
| **Ishizuka et al., *Nature* 2019** (B16 ADAR1) | `30559380` | 沿用同款 **2,368 基因**靶向子库 | 同上 |
| **Griffin et al., *Nature* 2021** (B16/LLC SETDB1) | `33953401` | 表观遗传靶向子库（仅 **936 基因**）；且 ORCS 仅存无符号 STARS score | 同上 |
| **Dervovic et al., *Nat Commun* 2023** (肺癌 Serpinb9) | `37258521` | 免疫溶细胞相关靶向子库（仅 **573 基因**） | 排除 |
| **Wang et al., *Cell* 2021** (4T1 Cop1) | `34582788` | MusCK 半全基因组靶向库（**~4,787 基因**） | **保留但隔离**：归入 `TARGETED_VALIDATION_PANEL`，作为外部 4,787 基因体内 ICB 独立验证面板（见 D3） |
| **Joung et al., *Nat Commun* 2022** (BCL2/B3GNT2) | `35338165` | **CRISPRa 过表达激活筛选**（Gain-of-function），与敲除方向与机制不同 | 严守防线 3，绝不与 KO/CRISPRi 混算 |
| **Patel et al., *Nature* 2017** (Mel624 2CT) | `28783722` | 本地已核实 `MOESM3` 仅 554 基因单向分值，`MOESM4` 为 RNA-seq | 维持 `EXCLUDE_UNSIGNED_OR_ONESIDED` |

> **顺便提醒（本地已有未开发资源）**：`data_raw/crispr_immune/human_studies/Sheffer_2021_NK_NatGenet_MOESM3.xlsx` 已在本地且含 **HT29 / SW620 / HCT15** 三株人源结直肠癌全基因组 NK 杀伤 MAGeCK 表；若后续想在补充材料增加“NK 杀伤 vs CTL 杀伤反转对照”，可直接解析，无需再下载。

---

## 四、推荐的最小高效执行顺序（先下哪几篇最快见效？）

如果时间紧张，按以下 **2 步阶梯**下载即可在最短时间内跑通全场景跨研究 LOSO：

### 第一梯队（最快 1 天内拿到，立刻解锁全部三大场景跨研究 LOSO）：
1. **D1**：`BIOGRID-ORCS-ALL-homo_sapiens-2.0.18.screens.tar.gz`（官方直链一键下载，先扫出里面现成的人源全基因组双向表，往往能直接省去手工找表！）
2. **A1 (`Vredevoogd 2019`) + A2 (`Kearney 2018`) + A3 (`Hou 2021`)** → 解锁 **`CTL_Coculture`**（从 1 篇 → 4 篇）与 **`Cytokine_TNFa`**（从 1 篇 → 2 篇）跨研究 LOSO；
3. **B1 (`Wang 2021 GBM`) + B2 (`Arenas 2021 HER2`) + B3 (`Singh 2020 NALM6`)** → 将 **`CAR-T_Coculture`** 扩充至 **5 篇**（其中实体瘤 4 篇）；
4. **C1 (`Oh 2024 抗PD-1`) + C2 (`Feng 2024 EMT6/MC38`) + C3 (`Gut 2024 Hepa1-6`) + C4 (`Zorea 2023 ID8`)** → 解锁 **`InVivo_ICB / InVivo_Immune`** 跨研究 LOSO（从 1 篇 → 5 篇）。

### 下载完毕后的自动接入与复跑流程（零手工改主算法）：
1. 将下载的文件放入 `data_raw/crispr_immune/loso_expansion/`（`D1` 放 `data_raw\crispr_immune\`）；
2. 由 AI 写增量解析函数接入 `scripts/02_clean_layer1_crispr.py`（自动完成：基因名清洗 + 鼠转人同源映射 + 正对照 `B2M/IFNGR1/JAK1` & `PTPN2/TRAF2/ADAR` 方向审计 + `frac_neg` 双向检验 + Unit-MAD Z 标准化）；
3. 升级 `scripts/06_module2_switches_and_benchmark.py` 第 313 行附近的 LOSO 代码块：从仅限 `CAR-T_Coculture` 推广为**自动对所有拥有 $\ge 2$ 篇独立研究的微环境（`CAR-T`、`CTL`、`InVivo_ICB/Immune`、`Cytokine_IFNg/TNFa`）统一执行严格 LOSO（同时清零同研究与同 `canonical_model_key` 模型）**，并将 `D3 (Wang 2021 4,787 基因)` 加入独立外部面板验证表；
4. 一键重跑 `02` → `05` → `06`（必要时再重跑 `07`、`08` 检查靶点榜单稳健性），直接更新 Figure 1–3 与 LOSO 统计主表。
