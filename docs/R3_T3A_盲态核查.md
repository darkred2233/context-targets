# R3 T3A-0 · 临床面板和治疗时间轴盲态核查

2026-12-11。下载 cBioPortal 的 Samstein `tmb_mskcc_2018` 和 `msk_chord_2024` 公开归档，使用固定 SHA-256 核对文件。IMPACT 四个面板使用 DataHub 提交 `d5f07cdbc33a25089222f91c6ec07a972da783a4` 的基因清单。分析入口只读获准的患者、样本、变异、面板和治疗起点字段。产出只报告覆盖、携带人数和比较可行性。 [归档与面板指纹](../results/tables/r3_translational/t3a_blind_source_manifest.csv) · [cBioPortal 数据输入规范](https://docs.cbioportal.org/file-formats/)

## 基因定义和面板覆盖

风险集为 T1b 冻结的 `Tumor_Flip_Alarm` 或 `Tumor_Resistance_Only`，共 701 个基因。两个敏感性集合独立剔除 D1 的 14 个 MHC-I/IFN 基因或计划列出的 B2M、JAK1、JAK2、STAT1、IFNGR1、IFNGR2 六个基因。正向集为 T2 在 `570ef61` 冻结的广谱增敏 Top-200。

| 公共面板 | 字典符号数 | 风险覆盖 / 701 | 去 D1 轴风险覆盖 / 690 | 广谱增敏覆盖 / 200 | Samstein 突变面板样本 | MSK-CHORD 代表样本 |
|---|---:|---:|---:|---:|---:|---:|
| IMPACT341 | 341 | 35 | 31 | 11 | 259 | 1,018 |
| IMPACT410 | 410 | 39 | 35 | 12 | 985 | 3,968 |
| IMPACT468 | 469 | 46 | 40 | 14 | 417 | 12,846 |
| IMPACT505 | 505 | 47 | 41 | 13 | 0 | 7,116 |

`IMPACT468` 保留发布字典所列的 469 个符号。面板版本间的基因覆盖逐一计算。MSK-CHORD 另有 2 例罕见血液面板样本，四面板主口径中保持未知。基因是否可评按对应分子 API 的 `data_gene_panel_matrix` 与 sequenced case list 计算。Samstein 的患者样本 `GENE_PANEL` 与突变 profile 有 38/1,661 条不一致，保留原字段作审计，突变 profile 用于风险暴露及校正。 [IMPACT468 字典](https://github.com/cBioPortal/datahub/blob/d5f07cdbc33a25089222f91c6ec07a972da783a4/reference_data/gene_panels/data_gene_panel_impact468.txt) · [盲态覆盖表](../results/tables/r3_translational/t3a_blind_panel_and_timeline_audit.csv)

## Samstein ICB 携带者与正式分析输入

共 1,661 人，各 1 份肿瘤样本，来源队列为接受 ICB 后从首剂 ICB 起测生存。冻结的突变代理要求 MAF `Mutation_Status=SOMATIC` 且为 `Nonsense_Mutation`、`Frame_Shift_Del`、`Frame_Shift_Ins` 或 `Splice_Site`，同人同基因只计一次。34 条截短记录因体细胞状态未知或不符而排除。该公共归档有 MAF 和结构变异记录，缺少基因离散 CNA 表。携带率对应体细胞截短突变代理。 [Samstein 论文方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC6365097/#S17) · [cBioPortal 对剪接位点和拷贝数的定义](https://docs.cbioportal.org/user-guide/faq/)

| 集合 | 可评人数 | 携带者 |
|---|---:|---:|
| 肿瘤风险集 | 1,661 | 587 |
| 风险集去 D1 14 基因或方案指定六基因 | 1,661 | 576 |
| 广谱增敏 Top-200 | 1,661 | 144 |

20 个预列或面板覆盖的集合成员达到 15 个严格截短携带者。`ARID1A` 134、`KMT2D` 118、`NF1` 105、`PTEN` 75、`SETD2` 62、`STK11` 60、`KDM6A` 45、`SMARCA4` 41、`CREBBP` 37、`KMT2A` 33、`EP300` 31、`STAG2` 26、`NF2` 25、`B2M` 22、`NSD1` 22、`CASP8` 19、`KEAP1` 19、`BRCA1` 16、`SPEN` 16、`MEN1` 15。`JAK1` 14、`JAK2` 11，`CD58` 的公共面板覆盖为 0。`STK11` 与 `KEAP1` 属预列机制个案，在冻结风险集外。单基因按自身面板可评人数设置对照。`AGE_AT_SEQ_REPORT` 为测序报告时年龄，字典单位为天，缺失 1 人，TMB 字段覆盖全体。 [单基因覆盖和携带者清单](../results/tables/r3_translational/t3a_samstein_blind_single_gene_coverage.csv)

正式评价可在协议冻结后连接 `data_raw/clinical_icb/somatic_lof/tmb_mskcc_2018_blind_exposures.parquet`。该内部中间表 SHA-256 为 `015ec4363f8d0e9406f84408d5db45a686f6bfde5bf0d86c3af282c7f4189b10`，含患者及样本 ID、临床协变量、`mutation_panel`、`risk_any`、`risk_nonclassical`、`risk_nonclassical_six`、`tier1_top200` 及对应可评基因计数，单基因为 `lof_<gene>`。无面板覆盖值为空。风险集合达到了可作单队列关联分析的人数。当基线免疫治疗前后采样顺序未在公开表中提供时，单队列关联解释保留该时间边界。

## MSK-CHORD 时间起点与治疗组可比性

- 队列团队将治疗时间轴 day 0 定义为首次肿瘤测序结果，`Treatment` 行记录在 MSK 实际给药，负日数界定 MSK 内早于该原点的治疗。患者表 OS 字典写作首份已测序样本日期，并描述使用第一份测序标本的测序日期。可公开核对的标本时间线仅有相对日和样本 ID，24,951/25,040 个测序事件记录在 day 0。缺少可独立核对的测序报告日期和 OS 原点日期，无法逐患者证实两个量表共用同一参考时刻。既往院外用药只有标记，药品及开始日期不可还原。24,950 人有 21,444 人具备首次已登记的系统治疗日，其中 14,933 人先治疗后到达测序时间点，6,511 人在该点或之后启动治疗。院外既往用药 4,753 人，未知或缺失 5,396 人。与 Samstein 有 501 个患者 ID 重合。 [队列团队的时间轴答复](https://groups.google.com/g/cbioportal/c/ppjCrkcLt2M) · [MSK-CHORD 原报告](https://doi.org/10.1038/s41586-024-08167-5)
- 严格盲态可行性子集选最早测序样本，要求先测序或同日，既往院外药物标记为无，并排除与 Samstein 重复的 ID。以第一天的已知给药类型划分含明确 ICB 药名组和仅化疗或靶向组，同癌种至少有两个治疗组。基线地标分析若正式开启，应用首治日起算，或以测序为原点在首治日延迟进入。两者均以同期治疗比较为前提。 [按癌种与用药分组的核查表](../results/tables/r3_translational/t3a_mskchord_blind_first_treatment_by_cancer.csv)
- 在这套资格规则下，含 ICB 598 人和比较组 3,041 人，风险集严格截短携带 194 和 661 人，加入离散 CNA `-2` 深缺失候选后分别为 205 和 718 人，达到预设人数下限。`-2` 为公开数据推断的深缺失。所有 CNA 阳性均要求相应 CNA 面板覆盖并有数值。 [离散拷贝数解释](https://docs.cbioportal.org/user-guide/faq/#what-do-amplification-gain-deep-deletion-shallow-deletion-and--2--1-0-1-and-2-mean-in-the-copy-number-data)
- 579/598 个 ICB 资格人来自 NSCLC，余下 4 类癌种只有 1–15 个 ICB 人。NSCLC 比较组 1,306 人，风险载荷在两臂分别为 191 和 328 人。公开患者表所含 `STAGE_HIGHEST_RECORDED` 是全程最高分期，`CURRENT_AGE_DEID` 是当前年龄。仅凭负日数、既往用药标记及达到人数门槛，无法确认一线适应证、驱动分层与基线分期可交换。H2 治疗交互保持未开封。NSCLC 子集留作可另行核对时间原点与基线协变量的候选。 [公开字段来源](https://github.com/cBioPortal/datahub/tree/master/public/msk_chord_2024)

## 复现

```powershell
python scripts/23a_t3a_blind_cohort_audit.py --tier1-list results/tables/r3_translational/t2_frozen_tier1_top200.csv
```
