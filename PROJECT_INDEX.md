# Context-Targets 项目文件与代码总索引

更新日期：2026-12-14

## 当前主分析 · v3 仅亲本基准

[项目入口](README.md) · [研究主稿](docs/Context-Targets_研究主稿.md) · [前 25 分诊](docs/V3_仅亲本Top25分诊总表.md)

| 脚本 | 主要产物 |
|---|---|
| [44 亲本重算](scripts/44_clean_parental_v3_recompute.py) | [主表](results/tables/v3_clean/discover_clean_parental.csv)、[背景对照](results/tables/v3_clean/parental_vs_mixed_audit.csv)、[36 臂严格留出](results/tables/v3_clean/loso_38arms_parental_alarm.csv)与 [2022 年回放](results/tables/v3_clean/historical_parental.csv) |
| [45 复核](scripts/45_v3_benchmarks_and_nulls.py) | [独立参考](results/tables/v3_clean/independent_risk_and_positive_audit.csv)、[等预算](results/tables/v3_clean/equal_budget_protection_vs_recall.csv)、[随机零命中](results/tables/v3_clean/temporal_replay_null_audit.csv)、[P0 敏感性](results/tables/v3_clean/p0_descriptive_and_leave_k_out.csv) |
| [46 分诊](scripts/46_export_clean_top25_triage.py) | [Core 前 25](results/tables/v3_clean/top25_clean_parental_triage.csv) |
| [47 主图](scripts/47_v3_figures.py) | [v3 图 1–6](results/figures/v3_clean/) |
| [回归测试](scripts/test_v3_clean.py) | 覆盖亲本筛选、排名、风险、时间回放、P0 和图表 |

## 上游分析与数据

原始数据与中间矩阵保存在本地。运行条件和命令见[复现说明](REPRODUCIBILITY.md)，封存范围和自检命令见文末。历史分析沿用各自的候选集与评价规则，引用当前结果时请使用页首的 v3 表格。

| 目录 | 内容 |
|---|---|
| [scripts/](scripts/) | 编号分析脚本、共享模块和回归测试 |
| [docs/](docs/) | 研究主稿、预注册、来源记录与分析报告 |
| [results/tables/](results/tables/) | 分阶段结果表及输入指纹 |
| [results/figures/](results/figures/) | v3 主图与各阶段分析图 |
| [results/independent_ccnf_mrps9/](results/independent_ccnf_mrps9/) | CRC-09 类器官复核代码与结果 |

## 历史分析阶段

| 阶段 | 日期 | 核心问题 | 脚本范围 | 核心报告 | 结果目录（表 / 图） | 状态与一句话结论 |
|---|---|---|---|---|---|---|
| **Stage 1：四层建库与 12 月审计** | 11/29–12/01 | 搭建四层基准，评估跨环境反转噪声与严格留出排序 | `00`–`09` | [免疫环境实验结果_2026-12-01.md](docs/免疫环境实验结果_2026-12-01.md) | `module1`–`module4`、`december_audit` | 确认 214 个反转候选（eFDR 32.7%）；分环境 EB 优于 RRA，整体与 Global 持平。 |
| **Stage 2：因果检验与类器官复核** | 12/03–12/05 | 随机对照临床交互、CausalPFN、DepMap DML 开关与 CRC-09 复核 | `10`–`15` + `results/independent_ccnf_mrps9/` | [因果分析实验报告_2026-12-03.md](docs/因果分析实验报告_2026-12-03.md) · [CausalPFN 方法](docs/CausalPFN_方法与结果.md) · [CRC-09 复核](results/independent_ccnf_mrps9/复核报告.md) | `causal`、`independent_ccnf_mrps9` | CM-025/JAVELIN 交互阴性；CausalPFN 未稳定区分获益人群；CCNF/MRPS9 联合检验未过。 |
| **Stage 3：边界诊断与 R1 预警** | 12/07 | 设计可识别性（D2）、方差分解（D1）、跨环境迁移（Q1）与 R1 门控 | `16`–`19` | [D2/D1 报告](docs/D2_D1_真实数据实验报告_2026-12-07.md) · [Q1 报告](docs/Q1_跨环境迁移.md) · [R1 报告](docs/R1_模块一门控留出验证.md) | `diagnostics`、`router` | 环境仅占基因方差 1.32%（研究+模型占 26%）；R1 预警在老数据留出反噬率 17.88% vs 4.31%。 |
| **Stage 4：R2 共依赖网络借力** | 12/09 | DepMap 共依赖图 / CORUM 能否提升跨研究留出排序 | `20a`、`20` | [R2_CoEB_实验报告.md](docs/R2_CoEB_实验报告.md) | `r2_coeb` | 完成（未过主检验）。整体持平 Global，真实网络未优于置换图；仅高异质 Top-500 池自适应有效。 |
| **Stage 5：R3 转化验证三关** | 12/11 | T1 好靶点保护、T2 纯生物正向发现、T3 临床 LOF 与试验核查 | `21a`–`24c` | [R3_T1](docs/R3_T1_实验报告.md) · [R3_T2](docs/R3_T2_实验报告.md) · [R3_T3](docs/R3_T3_实验报告.md) | `r3_translational` | 完成（三关主闸门未过）。肿瘤侧误杀临床靶点 0/49，但全身版误杀超 5%；Bio-Only 未胜 Global；Samstein LOF HR=0.973。 |
| **Stage 6：P0 外部盲测与 P1 复核** | **12/12** | 5 项全新独立外部筛选盲测 + 老数据等预算公平复核 | `25`–`29b` | [P0_P1_验证报告.md](docs/P0_P1_验证报告.md) | `p0_p1` | 外部 5 研究未复现明显差异（5.00% vs 4.04%，p=0.5625）；R1 在候选池等价于“环境最高 Z”。 |
| **Stage 7 · R4** | 12/12–12/13 | 排名、遗传及临床注释、敏感性分析 | `30`–`40`、`42`、`43` | [R4 验证报告](docs/R4_验证报告.md) · [历史查询工具](scripts/query_target.py) | `r4`、`r4_patch` | 旧版 Tail 排名与 v3 Core 排名分别保存。 |

## 上游脚本与共享模块

### 共享模块

| 文件 | 作用 | 主要调用方 |
|---|---|---|
| `scripts/immune_audit_common.py` | 12 月审计共用的路径与通用辅助函数 | `05b`、`06b`、`08b`、`09`、`21` |
| `scripts/causal_utils.py` | 因果分析通用工具（RMST、校准、自助法等） | `10`–`15` |
| `scripts/causal_learners.py` | C0/C1 样本外个体疗效估计器（含 CausalPFN 封装） | `10`、`11b`、`11d` |
| `scripts/diag_utils.py` | D2 设计矩阵可识别性检验与 D1 混合效应 REML 拟合 | `16`、`17` |
| [`scripts/r4_triage.py`](scripts/r4_triage.py) | IUIS 分诊、功能模块和自噬提示 | `40`、`46`、`query_target` |
| `scripts/router_stats.py` | R1 折内训练专用统计与预警计算 | `18`、`18b`、`18c`、`21` |
| [multiple_testing.py](scripts/multiple_testing.py) | Benjamini–Hochberg 多重检验校正 | `07`、`08` |
| [screen_arms.py](scripts/screen_arms.py) | 按研究、模型和环境合并筛选记录 | `42`、`44` |

### Stage 1：环境检查、四层数据清洗、主模块与 12 月审计

| 脚本 | 职责 | 主要输出 |
|---|---|---|
| `00_check_env.py` | Python 依赖与 `data_raw/` 就绪度自检 | 控制台报告 |
| `01_inventory_all_layers.py` | 四层原始数据盘点与 SHA-256 清单生成 | `results/tables/four_layer_data_manifest.{csv,json}` |
| `01b_icraft_audit.py` | ICRAFT 公开汇总库合规审计与补充筛选筛选 | `results/tables/december_audit/` |
| `02_clean_layer1_crispr.py` | 第 1 层（免疫 CRISPR + DepMap）清洗与标准化 | `data_processed/layer1_crispr/` |
| `03_clean_layer3_clinical_icb.py` | 第 3 层（6 个临床单药 ICB 队列）清洗 | `data_processed/layer3_clinical_icb/` |
| `04_clean_layer2_sc_and_layer4_drugs.py` | 第 2 层（患者单细胞）与第 4 层（药物/药敏）清洗 | `data_processed/layer2_single_cell/`、`layer4_drugs/` |
| `05_module1_context_atlas.py` | 模块一：跨环境图谱、双效/误伤靶点与图 1–2 | `results/tables/module1/`、`results/figures/module1/` |
| `05b_module1_flip_null_audit.py` | 12 月审计：反转置换零假设基线与同环境拆分对照 | `results/tables/december_audit/m1_*` |
| `06_module2_switches_and_benchmark.py` | 模块二：分子开关验证、LOSO/LOMO 基准与图 3 | `results/tables/module2/`、`results/figures/module2/` |
| `06b_module2_heterogeneity_eb_and_power.py` | 12 月审计：折内 Het-EB 消融、LMM 方差与功效模拟 | `results/tables/december_audit/m2_*`、`power.png` |
| `07_module3_sc_patient_matching.py` | 模块三：单细胞患者-靶点微环境匹配与图 4 | `results/tables/module3/`、`results/figures/module3/` |
| `08_module4_clinical_icb_validation.py` | 模块四：单药 ICB 基线消融、ChEMBL 分层与图 5–6 | `results/tables/module4/`、`results/figures/module4/` |
| `08b_module4_mhci_nk_interaction.py` | 12 月审计：6 队列去共线 `MHC-I × NK/CD8` 交互检验 | `results/tables/december_audit/m4_*` |
| `09_december_audit_report.py` | 汇总核对审计表并渲染 12 月 1 日完整审计报告 | `docs/免疫环境实验结果_2026-12-01.md` |

### Stage 2：因果分析 C0–C4 与校验

| 脚本 | 职责 |
|---|---|
| `10a_causal_inputs.py` | 获取并校验因果分析额外公开输入文件 |
| `10_causal_c0_semisynthetic.py` | C0：基于 CM-025 基线的半合成模拟基准（含 CausalPFN） |
| `11_causal_c1_cm025_prepare.py` | C1 准备：构建 CheckMate 025 随机对照分析集 |
| `11b_causal_c1_cm025_analysis.py` | C1 主分析：区分预后与预测交互效应 |
| `11c_causal_c1_csf.R` | C1（R）：基于 `grf` 因果生存森林的异质性检验 |
| `11d_causal_c1_validation.py` | C1 敏感性、出图与 JAVELIN 726 例独立验证 |
| `11e_causal_c1_independent.R` | C1（R）：独立生存模型复核 |
| `12_causal_c2_within_study_context.py` | C2：同研究同模型配对筛选反转核验 |
| `12b_causal_c2_transport.py` | C2：补充目录审计、元回归与设计加权 LOSO |
| `12c_causal_c2_lawson_panel.py` | C2：Lawson EMT6-HA 体外 CTL vs 体内免疫面板核验 |
| `13_causal_c3_depmap_dml.py` | C3：DepMap 遗传分子开关 DML 去混杂与阴性对照校准 |
| `13b_causal_c3_sensitivity.py` | C3：PLR 敏感性、谱系基准与全量开关证据表 |
| `14_causal_c4_mediation.py` | C4：9p21.3 缺失经 CTL/IFN 评分影响生存的中介分析 |
| `15_causal_verify.py` | C0–C4 独立数值核查、输入指纹与结果验证 |

> 另见独立目录 `results/independent_ccnf_mrps9/`：包含 `run_all.py` 与 `verify_sources.py`，用于 CRC-09 类器官的 `CCNF` / `MRPS9` 复核。

### Stage 3：D2/D1 诊断、R1 门控与 Q1 迁移

| 脚本 | 职责 |
|---|---|
| `16_diag_d2_identifiability_map.py` | D2：21 对环境对比的可识别性等级（I–IV 类）与图 2A–C |
| `17_diag_d1_variance_decomposition.py` | D1：筛选分数跨环境/研究/模型方差分解与图 2D–E 🔒 |
| `18_router_m1_gates_m2.py` | R1：预注册折内门控与嵌套稳定性评估 |
| `18b_router_results.py` | R1：研究级统计推断与图 3F–H 🔒 |
| `18c_router_h3_decomposition.py` | R1 事后分解：去 MHC-I/IFN 与 GPI 轴、A1/A2 分层 |
| `19_crosscontext_transfer.py` | Q1：按 D2 等级分层的 42 方向跨环境保留/反转率与图 2F |

### Stage 4：R2 共依赖网络借力排序

| 脚本 | 职责 |
|---|---|
| `20a_build_coessential_graph.py` | 从 DepMap 26Q3（及可选 CORUM）构建白化共依赖先验图 🔒 |
| `20_r2_coessential_eb_benchmark.py` | R2 嵌套留研究基准、图置换对照、高异质池分析与主图 🔒 |

### Stage 5：R3 转化验证 T1 / T2 / T3

| 脚本 | 职责 |
|---|---|
| `21a_curate_io_target_benchmark.py` | 校验并固化外部 IO 临床/临床前/风险参考集台账 |
| `21_t1_good_target_protection_and_two_tier_gate.py` | T1：两级门控、好靶点保护、Pareto 曲线与 Gate 1 判定 |
| `21b_t1_orthogonal_gate_seal.py` | T1b：解耦肿瘤侧与 T 细胞侧部署门控并封板 🔒 |
| `22a_fetch_opentargets_chembl_phase.py` | 获取版本化 Open Targets / ChEMBL 成药性注释（盲态） |
| `22_t2_translatable_target_discovery.py` | T2：区室匹配纯生物正向基准（Gate 2）与 Tier 1A/1B/2 路线图 |
| `22b_t2_roadmap_quality.py` | T2：Tier 1A Top-25 证据覆盖与 PubMed 文献初筛 |
| `23a_t3a_blind_cohort_audit.py` | T3A 盲态核查：cBioPortal 暴露覆盖与时间起点审计（不读结局） |
| `23_t3a_clinical_lof_validation.py` | T3A 正式生存检验：Samstein 1,660 人 LOF Cox 回归 |
| `24c_t3c_clinical_trial_audit.py` | T3C：ClinicalTrials.gov 临床试验终止原因辅助审计 |

### Stage 6：P0 独立外部验证与 P1 等预算复核

| 脚本 | 职责 |
|---|---|
| `25_r1_equal_budget.py` | P1：76 折历史数据等预算公平比武与最高分阈值核查 🔒 |
| `26_p0_power.py` | P0：开盒前设计功效模拟与理想情景网格 🔒 |
| `27_p0_blind_audit.py` | P0 阶段 1：外部文件元数据、基因映射覆盖与盲态封存 🔒 |
| `28_p0_external.py` | P0 阶段 2：外部验证主程序（请通过 `28b` 入口运行以修复索引名） 🔒 |
| `28b_p0_run.py` | P0 正式运行适配器：在不改冻结 `28` 字节的前提下修复 `gene` 轴名 🔒 |
| `29_verify_p0_p1.py` | P0/P1 自动化单元测试与封存完整性校验（10 项断言） |
| `29b_p0_p1_figure.py` | 生成 P0/P1 主图（`p0_p1.{png,pdf}`）与逐研究剔除诊断 |

### Stage 7　R4 正向发现、安全分诊与封存后复核

| 脚本 | 功能 |
|---|---|
| [`30_r4_discover.py`](scripts/30_r4_discover.py) | 冻结现代与历史排名 |
| [`30a_r4_inputs.py`](scripts/30a_r4_inputs.py) | 载入历史 DepMap 和 TCGA |
| [`31a_r4_trials.py`](scripts/31a_r4_trials.py) | 联合试验登记核查 |
| [`31b_r4_pubmed.py`](scripts/31b_r4_pubmed.py) | 临床前论文检索 |
| [`31c_r4_prior.py`](scripts/31c_r4_prior.py) | 回查早期证据 |
| [`31d_r4_evidence.py`](scripts/31d_r4_evidence.py) | 汇编证据 |
| [`31e_r4_adjudicate.py`](scripts/31e_r4_adjudicate.py) | 人工判定修正 |
| [`32_r4_genetic_safety.py`](scripts/32_r4_genetic_safety.py) | IUIS 富集和 OncoKB 注释 |
| [`33_clinical_audit.py`](scripts/33_clinical_audit.py) | 试验与耐药回溯 |
| [`34_r4_literature.py`](scripts/34_r4_literature.py) | 候选文献检索 |
| [`35_r4_external.py`](scripts/35_r4_external.py) | 外部正向验证 |
| [`36_r4_clinical.py`](scripts/36_r4_clinical.py) | 阳性基准与区间 |
| [`37_r4_cards.py`](scripts/37_r4_cards.py) | 生成候选档案 |
| [`38_r4_diagnostics.py`](scripts/38_r4_diagnostics.py) | 独立验算、逐项消融和外部候选核对 |
| [`39_r4_figure.py`](scripts/39_r4_figure.py) | 生成 R4 四联主图 |
| [`40_r4_query_data.py`](scripts/40_r4_query_data.py) | 生成 R4 查询工具所需的 [Tail 历史数据表](results/tables/r4/top25_tail_triage_summary.csv) |
| [`42_orthology_and_weight_patch.py`](scripts/42_orthology_and_weight_patch.py) | 封存后人鼠同源、环境权重敏感性与物种分布，输出至 [r4_patch](results/tables/r4_patch/) |
| [`43_trial_deconfound_patch.py`](scripts/43_trial_deconfound_patch.py) | 联用试验分期、类别与组内方案去重审计 |
| [`test_r4_patch.py`](scripts/test_r4_patch.py) | 封存后复核结果与分诊一致性测试 |
| [`query_target.py`](scripts/query_target.py) | 只读靶点查询 CLI 工具，输出双轨分诊卡及可选离线交互 HTML 报告 |

---

## 分析报告与研究方案

[研究主稿](docs/Context-Targets_研究主稿.md) · [v3 前 25 分诊表](docs/V3_仅亲本Top25分诊总表.md)

- **R4**　[验证报告](docs/R4_验证报告.md) · [临床回溯](docs/R4_临床回溯.md) · [临床扩充](docs/R4_临床扩充.md) · [候选档案](docs/R4_候选档案.md) · [分析方案](docs/R4_分析方案.md) · [遗传安全注释](docs/R4_遗传安全注释.md)
- **P0/P1**　[外部验证报告](docs/P0_P1_验证报告.md)
* **R3 转化三关报告**：[R3_T1_实验报告.md](docs/R3_T1_实验报告.md) · [R3_T2_实验报告.md](docs/R3_T2_实验报告.md) · [R3_T3_实验报告.md](docs/R3_T3_实验报告.md)
* **R2 排序报告**：[R2_CoEB_实验报告.md](docs/R2_CoEB_实验报告.md)
* **Stage 3 诊断与 R1 报告**：[D2_D1_真实数据实验报告_2026-12-07.md](docs/D2_D1_真实数据实验报告_2026-12-07.md) · [Q1_跨环境迁移.md](docs/Q1_跨环境迁移.md) · [R1_模块一门控留出验证.md](docs/R1_模块一门控留出验证.md)
* **Stage 1–2 综合报告**：[免疫环境实验结果_2026-12-01.md](docs/免疫环境实验结果_2026-12-01.md) · [因果分析实验报告_2026-12-03.md](docs/因果分析实验报告_2026-12-03.md) · [CausalPFN_方法与结果.md](docs/CausalPFN_方法与结果.md)

### 预注册协议、分析方案与输入指纹
* **P0/P1**：[P0_P1_分析方案.md](docs/P0_P1_分析方案.md) 🔒 · [P0_外部清洗规则.md](docs/P0_外部清洗规则.md) 🔒
* **R3**：[R3_预注册.md](docs/R3_预注册.md) · [R3_T1b_封板协议.md](docs/R3_T1b_封板协议.md) · [R3_T2_预注册.md](docs/R3_T2_预注册.md) · [R3_T3_预注册.md](docs/R3_T3_预注册.md) · [R3_T1_输入指纹.txt](docs/R3_T1_输入指纹.txt) · [R3_T2_输入指纹.txt](docs/R3_T2_输入指纹.txt) · [R3_T3_输入指纹.txt](docs/R3_T3_输入指纹.txt)
* **R2**：[R2_预注册.md](docs/R2_预注册.md) · [R2_共依赖借力排序方案.md](docs/R2_共依赖借力排序方案.md)
* **R1 / C1 / 类器官**：[R1_预注册.md](docs/R1_预注册.md) · [C1_预注册分析计划.md](docs/C1_预注册分析计划.md) · [CCNF与MRPS9_独立复核实验计划.md](docs/CCNF与MRPS9_独立复核实验计划.md)

### 来源审计、盲态核查与参考台账
* **P0 来源检索与清洗审计**：[P0_外部来源扩查.md](docs/P0_外部来源扩查.md) 🔒 · [P0_公共存档补查.md](docs/P0_公共存档补查.md) 🔒 · [P0_体内与待补证复核.md](docs/P0_体内与待补证复核.md) 🔒
* **R3 参考集与盲态核查**：[R3_IO_基准来源与纳入规则.md](docs/R3_IO_基准来源与纳入规则.md) · [r3_io_benchmark_evidence.tsv](docs/r3_io_benchmark_evidence.tsv) · [R3_T2_成药性来源.md](docs/R3_T2_成药性来源.md) · [R3_T3A_盲态核查.md](docs/R3_T3A_盲态核查.md) · [R3_T3B_盲态准入核查.md](docs/R3_T3B_盲态准入核查.md) · [R3_外部验证数据核查.md](docs/R3_外部验证数据核查.md)
* [补充筛选数据清单](docs/LOSO_补充免疫CRISPR数据清单.md)

## 封存文件与输入指纹

下列文件被本地 SHA-256 封存或输入指纹精确锁定，任何移动路径、重命名、代码格式化或更改换行符的操作都会导致校验失败：

1. **P0/P1 封存集**（由 `results/tables/p0_p1/p0_blind_seal.json`、`p0_evaluation_seal.json` 及 `.gitattributes` 锁定，由 `python scripts/29_verify_p0_p1.py -v` 校验）：
   * 脚本：`scripts/17_diag_d1_variance_decomposition.py`、`scripts/25_r1_equal_budget.py`、`scripts/26_p0_power.py`、`scripts/27_p0_blind_audit.py`、`scripts/28_p0_external.py`、`scripts/28b_p0_run.py`
   * 文档：`docs/P0_P1_分析方案.md`、`docs/P0_外部清洗规则.md`、`docs/P0_外部来源扩查.md`、`docs/P0_体内与待补证复核.md`、`docs/P0_公共存档补查.md`
   * 结果表：`results/tables/p0_p1/p0_blind_seal.json`、`p0_evaluation_seal.json`、`p0_sources.csv`、`p0_arms_plan.csv`、`p0_training_only.csv`、`p0_blind_coverage.csv`、`p0_design_power.csv`；以及 `results/tables/r3_translational/t1b_deployment_gates_master.csv`、`results/tables/router/r1_h3_gene_level.csv`、`results/tables/december_audit/m1_gpi.csv`
2. **R3 T1/T2/T3 输入指纹集**（见 `docs/R3_T1_输入指纹.txt`、`R3_T2_输入指纹.txt`、`R3_T3_输入指纹.txt`）：
   * 额外锁定了 `scripts/06_module2_switches_and_benchmark.py`、`18b_router_results.py`、`20_r2_coessential_eb_benchmark.py`、`20a_build_coessential_graph.py`、`21b_t1_orthogonal_gate_seal.py`、`router_stats.py`、`immune_audit_common.py` 及对应结果表与本地数据文件。
3. **R4 排名指纹**见 [ranking_seal.json](results/tables/r4/ranking_seal.json)，使用 `python scripts/30_r4_discover.py` 校验已有封存。临床基准的修正版指纹另由脚本 36 核对。


---

## 验证命令

在仓库根目录运行。第一条命令只用仓库内发布的结果，后续检查还需要本地数据和相应依赖。

```powershell
python scripts/test_v3_clean.py -v
python scripts/29_verify_p0_p1.py -v
python scripts/30_r4_discover.py
python scripts/test_r4_patch.py -v
python scripts/15_causal_verify.py
```
