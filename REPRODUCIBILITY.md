# 数据来源与上游分析复现

[项目主页](README.md) · [脚本索引与封存范围](PROJECT_INDEX.md) · [当前主分析](docs/Context-Targets_研究主稿.md)

本文记录构建 v3 输入所用的历史流程。已发布的 v3 结果见 [主表](results/tables/v3_clean/) 和 [图表](results/figures/v3_clean/)。旧版 R4 查询数据使用 Tail 排名，与 v3 的 Core 展示名单分开。

## 数据来源与研究设计

| 数据层 | 主要数据 | 在分析中回答的问题 |
|---|---|---|
| 扰动实验 | 136 套免疫 CRISPR 筛选（含 BioGRID ORCS 2.0.18、手整人源/鼠源研究及 ICRAFT 新增 8 项合规研究）、DepMap 26Q3 2D 细胞系（1,361 株）、3D 类器官（18,159 基因）、DepMap 24Q4 多组学 | 基因扰动在何种条件下使肿瘤增敏？跨环境反转有多少超出噪声基线？同一扰动是否损伤原代人 T 细胞？ |
| 患者单细胞 | 黑色素瘤 GSE115978（32 例，7,186 细胞）与 GSE120575（32 例，16,173 免疫细胞），结直肠癌 GSE132465（23 例，47,285 细胞） | 靶点在目标细胞中是否可检出？患者是否具备实验对应的微环境条件？ |
| 临床免疫治疗 | 6 个基线单药 ICB 队列：IMvigor210（348 例）、Braun 2020（181 例单药）、Liu 2019（121 例）、Riaz 2017（51 例 Pre）、Gide 2019（41 例单药 Pre）、Hugo 2016（26 例去重基线） | 治疗前转录本可测性、病理分型一致性，以及预设 `MHC-I × NK/CD8` 机制交互在单药队列中的可验证边界 |
| 药物与药敏 | DGIdb、ChEMBL 33 一级直接作用记录、CIViC 及 CTRP 药敏数据（822 株细胞系、544 种化合物） | 哪些候选具备高选择性获批抑制剂？同一药物是否共抑制泛必需亚基或 T 细胞风险靶点？ |

**筛选质控与效应方向。** 按实验对照统一效应方向，肿瘤细胞侧与免疫细胞侧分别处理。136 套筛选中，74 套为全基因组双向核心筛选（肿瘤侧 63 套 / 18 项研究、免疫侧 11 套），34 套无符号/单向筛选、5 套小规模靶向库与 1 套小胶质细胞 FACS 被排除；15 套靶向筛选臂用于独立外部验证（含 `Gut 2024` 子集面板登记），4 套 NK 清除对照与 3 套辅助筛选单列。在肿瘤细胞筛选中，负 Z 值表示敲除使肿瘤对免疫压力更敏感，正值表示更耐受；在原代 T 细胞筛选中，负值表示损伤 T 细胞功能或适应度。

---

## 复现环境

在仓库根目录执行命令。原始数据和中间矩阵不随仓库分发，数据清单见 [four_layer_data_manifest.csv](results/tables/four_layer_data_manifest.csv)。主流程使用 [requirements.txt](requirements.txt)，因果分析另见 [requirements-causal.txt](requirements-causal.txt)。带有封存参数的步骤依赖原 Git 历史，请保留完整提交记录。

已有封存文件时，请按[封存校验与增量复核](PROJECT_INDEX.md)执行。以下历史全流程仅供在独立副本中重建数据时参考，避免覆盖封存输入。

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

# 8. R4 排名校验、补充分析和历史查询数据
python scripts/30_r4_discover.py
python scripts/38_r4_diagnostics.py
python scripts/39_r4_figure.py
python scripts/42_orthology_and_weight_patch.py
python scripts/43_trial_deconfound_patch.py
python scripts/40_r4_query_data.py

# 9. R4 历史查询工具（只读封存 R4 底表，支持命令行卡片与离线 HTML 导出）
python scripts/query_target.py --route IUIS_hold --top 10
python scripts/query_target.py --genes TRAF2 ATG9A EPG5 PTPN2 SOCS1 IKBKG ADAR RIPK1 B2M
python scripts/query_target.py --top 25 --html results/tables/r4/top25_interactive_report.html
python scripts/test_r4_patch.py -v
```

**因果分析（10–15）。** 按报告中的依赖、输入下载及 Python/R 顺序执行。各阶段入口为 [10 模拟](scripts/10_causal_c0_semisynthetic.py)、[11 临床数据准备](scripts/11_causal_c1_cm025_prepare.py)、[12 筛选配对](scripts/12_causal_c2_within_study_context.py)、[13 分子开关](scripts/13_causal_c3_depmap_dml.py)、[14 中介分析](scripts/14_causal_c4_mediation.py)、[15 结果校验](scripts/15_causal_verify.py)。[完整复现顺序](docs/因果分析实验报告_2026-12-03.md#复现)


## 当前主分析

上游文件就绪后，按 [v3 复现步骤](README.md#如何复现) 运行脚本 44–47。编号 41 原用于组装旧版主图，现已停用。
