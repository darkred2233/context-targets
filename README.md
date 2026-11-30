# Context-Targets：肿瘤免疫微环境中的靶点筛选与患者样本匹配

同一基因受到抑制后，肿瘤细胞在一种免疫环境中可能更容易被清除，在另一种环境中却可能更耐受。Context-Targets 用公开的 CRISPR 筛选数据比较这种差异，同时检查干预同一基因是否会损害原代人 T 细胞的功能。随后，项目利用患者单细胞数据和免疫治疗队列，评估哪些样本具备实验所对应的微环境条件。

**主要发现**　在 4,830 个具有明显免疫扰动效应的基因中，631 个（13.1%）在不同环境中呈现相反的效应。按环境筛选得到 360 个在特定环境中增敏、但在全局平均排序中未进入前 300 名的候选靶点。跨研究验证显示，与秩聚合法相比，分环境排序选入的反向耐受靶点较少。以独立研究为单位比较，分环境方法与全局均值法的平均增敏效应差异未达统计学显著。

仓库包含分析代码、11 组图（图 1–6）及四个模块的 35 份 CSV 结果表。可以直接浏览[研究图表](results/figures)、[统计结果](results/tables)和[原始数据文件清单](results/tables/four_layer_data_manifest.csv)。

## 数据来源与研究设计

| 数据层 | 主要数据 | 在分析中回答的问题 |
|---|---|---|
| 扰动实验 | 125 个免疫 CRISPR 筛选，DepMap 26Q3 二维细胞系（1,361 株、18,434 个基因），三维类器官（18,159 个基因），DepMap 24Q4 多组学数据 | 基因扰动在何种条件下使肿瘤增敏？同一扰动对 T 细胞功能有何影响？ |
| 患者单细胞 | 黑色素瘤 GSE115978（32 例，7,186 个细胞）和 GSE120575（32 例，16,173 个免疫细胞），结直肠癌 GSE132465（23 例，47,285 个细胞） | 靶点在哪类细胞中可检出？患者的免疫微环境是否符合筛选实验的条件？ |
| 临床免疫治疗 | 主分析纳入 IMvigor210、Braun 2020、Liu 2019、Riaz 2017 和 Hugo 2016 五个免疫检查点阻断治疗（ICB）队列。Gide 2019 另行整理 | 治疗前的基因表达和微环境评分与病理分型、客观应答及总生存有何关联？ |
| 药物与药敏 | DGIdb、ChEMBL 33、CIViC 及 CTRP 药敏数据（822 株细胞系、544 种化合物） | 哪些候选有药物靶点注释？同一药物还涉及哪些可能影响细胞功能的靶点？ |

**筛选质量控制。** 按实验对照统一效应方向，分别处理肿瘤细胞和免疫细胞的数据。125 个筛选中，63 个全基因组筛选具有双向效应分数并通过质控，其中肿瘤细胞侧 52 个、免疫细胞侧 11 个。34 个无符号或单向评分筛选、5 个小规模靶向筛选及 1 个小胶质细胞分选实验被排除。另有 15 个靶向筛选臂用于外部验证，4 个 NK 细胞清除对照和 3 个辅助筛选单独整理。[逐项质控记录](results/tables/module1/m1_screen_qc_audit_102.csv)

**分数方向。** 各环境内的扰动效应按中位数和中位绝对偏差标准化。在肿瘤细胞筛选中，负 Z 值表示干预使肿瘤细胞对该环境中的免疫压力更敏感，正值表示更耐受。原代 T 细胞筛选衡量的是 T 细胞自身的功能，负值可能表示细胞因子产生或细胞适应能力下降。两类分数需分别解读。

## 主要结果

### 1. 不同免疫环境中的靶点效应（图 1–2）

核心排序采用五种实验环境，即 CAR-T 共培养、CTL 共培养、IFN-γ 刺激、TNF-α 刺激和体内 ICB。基因在至少三种环境中有测量值时才纳入比较。在 19,450 个可评估基因中，4,830 个在至少一种核心环境中的 Z 值达到 −2 或 +2。以这 4,830 个基因为分母，631 个（13.1%）在一种环境中表现为增敏（Z ≤ −2），在另一种环境中表现为耐受（Z ≥ +2）。将双向阈值提高至 ±2.5 后，有 258 个基因仍符合条件。[基因效应总表](results/tables/module1/m1_context_scorecard_master.csv) · [强反转基因表](results/tables/module1/m1_context_flip_genes.csv)

以抗原呈递相关基因 `B2M` 为例，其扰动在细胞毒性 T 细胞（CTL）共培养中表现为耐受（Z = +15.0），在自然杀伤（NK）细胞共培养中则表现为增敏（Z = −3.12）。在保留 NK 细胞的体内 ICB 模型中也观察到增敏（Z = −13.70）。Dubrot 研究中的 NK 细胞清除对照提供了判断这一效应是否依赖 NK 细胞的实验依据。[NK 细胞清除对照结果](results/tables/module1/m1_nk_depletion_flip_proof.csv)

| 候选类别 | 判定依据 | 结果 |
|---|---|---|
| [环境特异性增敏靶点](results/tables/module1/m1_hidden_context_gems_tcell_safe.csv) | 最强增敏环境的 Z ≤ −3.5，且比其余环境的平均值至少低 3。全局平均排名在前 300 名之外，并排除二维培养中的广泛必需基因及达到 T 细胞功能受损阈值的基因 | 360 个，其中 65 个在 DGIdb 中关联到获批药物。CAR-T 共培养中的例子为 `SLC7A5`，CTL 共培养中的例子为 `ATP13A1` |
| [双效候选靶点](results/tables/module1/m1_dual_benefit_targets.csv) | 肿瘤细胞筛选显示增敏，原代 T 细胞筛选同时显示功能增强，两者均达到预设阈值 | 224 个，其中 39 个关联到获批药物。代表基因包括 `RNF40`、`TRAF2` 和 `NCSTN` |
| [T 细胞功能受损风险靶点](results/tables/module1/m1_friendly_fire_mines.csv) | 肿瘤细胞筛选显示增敏，但抑制同一基因也降低了原代 T 细胞的功能指标 | 127 个，其中 90 个未被归为二维培养中的广泛必需基因。代表基因包括 `TRAF6`、`MAP3K7` 和 `JAK1` |

360 个环境特异性增敏靶点按增敏最强的实验环境分为五组，其中TNF-α 刺激 181 个，CTL 共培养 88 个，IFN-γ 刺激 39 个，体内 ICB 36 个，CAR-T 共培养 16 个。

在 458 对基因与药物的比较中，51 对的基因依赖性与药物敏感性达到预设的一致性标准（Spearman ρ ≤ −0.15，错误发现率 FDR < 0.05），包括 `GPX4` 与 1S,3R-RSL-3（ρ = −0.500）以及 `NCSTN` 与 RO4929097（ρ = −0.211）。[药敏相关性结果](results/tables/module1/m1_ctrp_crispr_crossval.csv)

### 2. 靶点排序的留出验证与分子特征分析（图 3）

项目借鉴 ICRAFT（*Immunity*, 2025）整合扰动与患者数据的研究思路。定量比较采用跨环境等权均值、跨筛选中位百分位秩和 Kolde 稳健秩聚合（RRA）三种全局排序基线。分环境方法根据训练数据中的独立研究数和筛选臂数，用经验贝叶斯方法调整环境特异效应的权重。各方法使用相同的候选基因范围。预处理时，39 个筛选臂中有 8 个进行了残差校正，以减少细胞内源生长依赖对免疫效应估计的影响。

**按模型留出（LOMO）。** 每轮训练均排除与测试臂使用同一细胞模型的全部筛选。28 个测试臂覆盖 20 个不同模型。分环境方法（`Context_Adaptive_EB`）排名前 50 的候选中，平均 32.79% 在留出实验中达到增敏阈值（Z ≤ −2），相当于候选集背景命中率的 9.96 倍。平均 Z 值为 −1.73，相对于全局均值法降低 0.244（双侧配对 Wilcoxon 检验，p = 0.020）。[逐臂结果](results/tables/module2/m2_lomo_benchmark_per_model.csv) · [配对检验](results/tables/module2/m2_lomo_paired_stats.csv)

**按研究留出（LOSO）。** 每轮排除整项测试研究，以及其他研究中使用相同模型的筛选。下表为 5 种环境、10 项研究中 30 个测试臂的平均结果。“反向耐受”指某个候选按增敏效应入选，实际在留出实验中却达到耐受阈值（Z ≥ +2）。

| 排序方法 | 前 50 名平均 Z | 增敏命中率 | 反向耐受比例 |
|---|---:|---:|---:|
| 分环境经验贝叶斯法 | −0.84 | 19.40% | 4.07% |
| 全局均值法 | −0.59 | 19.27% | 5.20% |
| 全局中位秩法 | −0.56 | 19.53% | 6.27% |
| Kolde 秩聚合法 | −0.47 | 24.00% | 10.40% |

以独立研究为统计单位，分环境方法与全局均值法的平均 Z 值差异未达显著（p = 0.85）。与 Kolde 法相比，分环境方法在 10 项研究中的 8 项降低了反向耐受比例（p = 0.0098）。排除 14 个主要组织相容性复合体 I 类（MHC-I）或干扰素（IFN）通路基因后，两种方法的反向耐受比例分别为 3.93% 和 4.67%（按测试臂比较，p = 0.26）。这表明上述差异主要集中在效应随环境反转的特定通路。[研究级配对检验](results/tables/module2/m2_all_contexts_loso_study_level.csv) · [通路敏感性分析](results/tables/module2/m2_loso_non_mhc_ifn_sensitivity.csv)

**独立靶向筛选。** Frangieh、Ramos 和 Martin 三项研究提供了 7 个外部评测组，均未参与训练。在其中 6 组，分环境方法所选靶点的平均 Z 值低于 Kolde 法。在 Ramos 的体内 CAR-T 筛选中，Kolde 法的命中率为 40%，分环境方法为 30%。在 Ramos 的体外筛选中，全局均值法的平均 Z 值最低。在 Martin 的 CT26 模型中，分环境经验贝叶斯法、全局均值法和 Kolde 法的命中率均为 0%，其余方法的命中率最高为 4%。[七组外部评测结果](results/tables/module2/m2_external_human_frangieh_benchmark.csv)

**分子特征与基因依赖性。** 将 1,118 株 DepMap 细胞系按癌种分层，划分为发现集（781 株）和验证集（337 株）。在控制癌种、倍性和全基因组加倍后，从 22 项分子特征中识别出 306 对与基因依赖性相关的特征和基因（Benjamini–Hochberg 校正，FDR < 0.05）。其中 283 对（92.5%）在验证集中方向一致，167 对（54.6%）方向一致且名义 p < 0.05。例如，18q 缺失与 `VPS4A` 依赖性相关。这些结果描述细胞系中的关联，患者层面的适用性仍需验证。[发现集与验证集结果](results/tables/module2/m2_validated_activation_switches_fdr05.csv)

### 3. 患者样本的靶点表达与微环境匹配（图 4）

对 GSE115978 的 32 例黑色素瘤患者，首先根据恶性细胞数量和测序覆盖度评估靶点表达能否可靠检出。随后检查样本是否具备实验提示的微环境条件，以及 CD8+ T 细胞中是否检出有功能受损风险的靶点。样本中恶性细胞少于 15 个时，对应记录标为资料不足。

共评估 1,280 个患者与靶点的组合，其中 628 个因资料不足而无法判断。其余 652 个组合来自 17 例患者，其中 217 个（33.3%）满足匹配条件，226 个（34.7%）与实验环境不匹配，209 个（32.1%）提示 T 细胞功能受损风险。这些百分比的分母是可评估的患者与靶点组合。[逐患者匹配结果](results/tables/module3/m3_gse115978_patient_target_audit.csv)

在 GSE120575 的 12 例应答者和 20 例未应答者中，按患者汇总 CD8+ T 细胞表达后，未应答组的 `RNF40` 和 `TRAF2` 表达较高，名义 p 值分别为 0.0134 和 0.0450。经预设面板的多重检验校正，两者均未达显著（FDR 分别为 0.121 和 0.203）。T 细胞功能受损风险靶点与环境特异性增敏靶点的 CD8+ T 细胞 RNA 检出率差异也未达显著（两组中位数分别为 15.8% 和 11.7%，双侧 Mann–Whitney 检验，p = 0.219）。判断功能影响仍需结合原代 T 细胞扰动结果。[免疫细胞表达分析](results/tables/module3/m3_gse120575_immune_target_audit.csv)

### 4. 临床队列中的表达、应答与药物注释（图 5–6）

**单药免疫治疗结局。** 主分析每位患者仅保留一份基线样本。五个队列共 775 例有应答数据，四个队列共 807 例有总生存数据。扰动基因集与权重在临床分析前固定，表达按队列标准化，合并生存分析采用按队列分层的 Cox 模型。仅用微环境评分区分应答者和未应答者时，合并 ROC 曲线下面积为 0.5704，区分能力有限。仅用与微环境匹配的靶基因表达评分时，该值为 0.4740。22 个候选靶点的单基因表达与总生存的关联经多重检验校正后均未达显著（最小 FDR = 0.469）。[临床评分比较](results/tables/module4/m4_clinical_benchmark_perf.csv)

**转录本可测性与病理分型。** 在未应答患者的肿瘤样本中，`NCSTN` 和 `ITGAV` 的表达约位于样本内第 96 百分位，`EGLN1` 约位于第 87 百分位。百分位描述转录本的相对丰度。比较两组患者时，`NCSTN` 在应答者中的基线表达更高（未应答组减应答组的 ΔZ = −0.281，FDR = 0.043）。在 IMvigor210 中，病理分类为炎症型的样本具有较高的 `JAK2`、`CD274` 和 `PSMB8` 表达，三者在病理分型间的差异经校正后均达到 FDR < 10⁻⁶。[病理与表达结果](results/tables/module4/m4_icb_refractory_targetable_population.csv)

**药物作用机制。** 将 ChEMBL 记录中的靶基因与候选基因逐一匹配，并统计同一药物关联的其他靶点。有 8 个候选基因未达到原代 T 细胞功能受损阈值，其对应药物在数据库中各关联 1–6 个靶点，其他共同靶点也未触发预设风险规则。例子包括 `NCSTN` 与 nirogacestat、`ITGAV` 与 abciximab、`EGLN1` 与 roxadustat。另一些药物涉及多个必需亚基，如 carfilzomib 对应的蛋白酶体记录。对于 `JAK1` 等候选，原代 T 细胞筛选还提示靶点本身可能影响 T 细胞功能。[22 个候选靶点的药物与风险注释](results/tables/module4/m4_master_4layer_drug_roadmap.csv)

## 图表索引

同名 PDF 文件可在各模块目录中下载。下列链接直接打开 PNG 预览。

| 图号 | 内容 |
|---|---|
| 图 1 | [A–B　不同环境的效应相关性与方向反转](results/figures/module1/fig1_context_atlas_overview.png) · [C–D　环境特异性增敏与全局排名](results/figures/module1/fig1_hidden_context_gems.png) |
| 图 2 | [A–B　肿瘤增敏与原代 T 细胞功能](results/figures/module1/fig2_friendly_fire_quadrant.png) · [C–D　NK 细胞清除对照与药物覆盖情况](results/figures/module1/fig2_nk_flip_and_druggability.png) |
| 图 3 | [A–B　按模型留出与外部筛选结果](results/figures/module2/fig3_external_benchmark.png) · [C–D　分子特征与基因依赖性](results/figures/module2/fig3_activation_switches.png) · [E　按研究留出的排序比较](results/figures/module2/fig3_strict_loso_all_contexts.png) |
| 图 4 | [A–B　患者样本与候选靶点的匹配结果](results/figures/module3/fig4_sc_patient_matching.png) · [C–D　免疫细胞中的靶点表达与 ICB 应答](results/figures/module3/fig4_sc_friendly_fire_icb.png) |
| 图 5 | [A–C　单药 ICB 队列的应答与生存分析](results/figures/module4/fig5_clinical_icb_validation.png) |
| 图 6 | [A–D　候选靶点表达、病理分型、9p21.3 缺失与药物作用机制](results/figures/module4/fig6_context_interaction_and_drugs.png) |

## 结果的适用范围

- **跨研究推广。** 部分环境可用于训练的独立研究较少。人源与小鼠模型、不同癌种及体内外实验的免疫细胞组成均有差异，应结合各环境的留出结果解读总体均值。
- **患者分层。** 单细胞数据可以评估目标细胞中的表达和微环境条件。细胞系中观察到的 18q 缺失与 `VPS4A` 依赖性的关联，尚待有配对拷贝数测量的患者样本验证。透明细胞肾癌队列中，9p21.3 缺失组的间质评分较高，但校正后的差异未达显著（FDR = 0.233）。[肾癌队列结果](results/tables/module4/m4_braun2020_del9p21_bridge.csv)
- **药理与临床外推。** 基因敲除可能同时影响蛋白的催化与支架功能，药物的作用范围和剂量效应需要单独评估。现有队列接受单药 ICB，缺少联合候选药物的对照组，因此联合治疗的疗效与安全性仍是待验证的问题。

## 数据获取与复现

浏览仓库中的图表和结果无需安装依赖。复现完整分析需要 Python 3.10 或更高版本，并按[原始数据文件清单](results/tables/four_layer_data_manifest.csv)和[补充筛选数据清单](docs/LOSO_补充免疫CRISPR数据清单.md)准备对应的公开数据。研究设计与早期计划见[研究计划](docs/新方向研究计划_特定肿瘤环境靶点发现.md)。

| 目录 | 内容 |
|---|---|
| `data_raw/` | 本地原始文件，按 `crispr_depmap/`、`crispr_organoid/`、`crispr_immune/`、`single_cell/`、`clinical_icb/`、`drug_perturbation/` 和 `reference/` 存放 |
| `data_processed/` | 脚本生成的标准化矩阵和分析缓存。此目录与 `data_raw/` 均由 Git 忽略 |
| [scripts](scripts) | 环境检查、数据整理及四个分析模块，按文件编号执行 |
| [results/figures](results/figures) · [results/tables](results/tables) | 按模块保存的图件、候选靶点、统计检验结果及临床评分 |

在项目根目录运行以下命令。先安装依赖并检查输入文件，再按编号整理数据、执行分析。

```bash
python -m pip install -r requirements.txt
python scripts/00_check_env.py

# 盘点原始文件，生成四层标准化数据
python scripts/01_inventory_all_layers.py
python scripts/02_clean_layer1_crispr.py
python scripts/03_clean_layer3_clinical_icb.py
python scripts/04_clean_layer2_sc_and_layer4_drugs.py

# 生成图 1–6 及各模块结果表
python scripts/05_module1_context_atlas.py
python scripts/06_module2_switches_and_benchmark.py
python scripts/07_module3_sc_patient_matching.py
python scripts/08_module4_clinical_icb_validation.py
```

四个分析脚本均支持 `--replot`。已有相应模块的缓存后，可用该参数重绘图表。例如，执行 `python scripts/06_module2_switches_and_benchmark.py --replot` 可重绘图 3。部分模块需要 `data_processed/` 下的中间文件，首次从仓库下载时需先生成这些文件。

## 许可

项目代码和自行生成的汇总结果采用 [MIT 许可证](LICENSE)。第三方数据的使用和引用遵循各数据源的许可条款。
