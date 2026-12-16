# Context-Targets | 免疫筛选的跨研究迁移与风险分诊

**仅亲本主分析修订版 · 2026-12-14**　[研究主稿](docs/Context-Targets_研究主稿.md) · [Core 前 25 分诊表](docs/V3_仅亲本Top25分诊总表.md) · [主图](results/figures/v3_clean/) · [结果表](results/tables/v3_clean/) · [项目索引](PROJECT_INDEX.md)

这个项目研究三个问题。公开免疫 CRISPR 筛选能分辨多少环境差异？一种排序换到其他研究后能保留多少信号？在相同复核名额下，各预警规则能找回多少已知风险，又会标记多少临床参考基因？

## 主要结果

- **六环境主分析覆盖 37 臂。** 63 条肿瘤核心筛选排除 Lawson 4 条特定敲除背景、ICRAFT_ICR85 改造株和 ICRAFT_ICR512 激活筛选，保留 57 条、45 臂、16 项研究。对齐基因符号后，45 臂重选活跃集的环境方差份额为 0.24%。去掉与另外 8 臂共用 NSG 参照的 ICB 比较后，37 臂的环境、模型和研究份额分别为 5.26%、4.64% 和 12.68%。两种设计的活跃集也有变化。[方差分解](results/tables/v3_clean/d1_variance_parental_vs_mixed.csv)
- **Core 前 100 名中有 98 个基因覆盖六环境，修订前为 77 个。** 合并实验臂前对齐人鼠同源和 HGNC 历史符号。Core 按研究汇总，Global 按臂汇总，均按实测覆盖率校正，再以研究数决定[环境权重](results/tables/v3_clean/v4_context_weights.csv)。等权对照见主表 `Core_Equal`。T 细胞与遗传风险另列。
- **内部留出的预警差距未在外部重现。** 36 臂严格留出沿用历史折内评分，预警组与未预警组反向率为 21.65% 和 5.10%。新主表在已开盲的 P0 五研究中分别为 3.00% 和 3.41%。P0 前 100 的净命中率按可测位置计算为 Global 26.91%、Core 26.17%，按计划名额计算为 19.86%、19.90%。仅作描述性比较。[内部留出](results/tables/v3_clean/loso_alarm_by_study.csv) · [外部预警](results/tables/v3_clean/p0_alarm_by_study.csv) · [两种分母](results/tables/v3_clean/p0_summary.csv)
- **每种规则复核 681 个候选时，Max-Z 召回 9/10 个独立肿瘤风险基因，覆盖 5/6 个通路簇。** 去掉参与上游方向质控的 3 个风险基因后召回 6/7，仍漏掉 STK11。对齐临床组标记 0/37，独立子组标记 0/17，其中 12 个在所有环境中均未达到任一方向的阈值。测定盲区限制了零标记的解释。[等预算比较](results/tables/v3_clean/equal_budget_protection_vs_recall.csv) · [通路与质控复核](results/tables/v3_clean/risk_recall_by_pathway_cluster.csv) · [17 个基因信号](results/tables/v3_clean/pos17_assay_visibility_audit.csv)
- **新增证据稀疏。** 现代 Core 前 100 命中 13 个阳性，全部来自 R3。2022 来源回放中，18 个新增收录和其中 3 个无早期检索信号的阳性均未进入前 100。随机零命中概率为 89.23% 和 98.12%。肿瘤完全敲除和短期体外读数无法确定炎症环境下正常器官的治疗窗。[独立标签](results/tables/v3_clean/independent_risk_and_positive_audit.csv) · [时间回放](results/tables/v3_clean/temporal_replay_null_audit.csv)

![图 3 逐研究外部净命中率与可测覆盖](results/figures/v3_clean/fig3.png)

## 如何复现

已安装 [Python 依赖](requirements.txt) 时，可直接运行 `python scripts/test_v3_clean.py -v` 检查仓库内的结果表和图形。

完整重算需要本地数据。Git 仓库未收录大型原始文件。需要筛选矩阵、DepMap 26Q3 与 22Q4、P0 原始资料和同源表、IUIS、R3 参考集，以及原封存文件。详见[全流程数据与命令](REPRODUCIBILITY.md)。已有上游产物时按下列顺序执行。

```powershell
python scripts/44_clean_parental_v3_recompute.py
python scripts/45_v3_benchmarks_and_nulls.py
python scripts/46_export_clean_top25_triage.py
python scripts/47_v3_figures.py
python scripts/test_v3_clean.py -v
python scripts/29_verify_p0_p1.py -v
python scripts/30_r4_discover.py
python scripts/15_causal_verify.py
python scripts/test_r4_patch.py -v
```

44 重算主表、方差、配对、严格留出及 2022 年回放排名。45 评估独立标签、等预算、时间随机基准与 P0。46 导出分诊表，47 输出六张 PNG 和 PDF。最后五条检查主分析和历史版本。为兼容已有文件，修订结果沿用 `v3_clean` 目录和 `loso_38arms_*` 文件名，实际严格留出为 36 臂。v3 使用事后修订规则，不能恢复 P0 的盲态。

## 版本与历史资源

- [v3 主表](results/tables/v3_clean/discover_clean_parental.csv) · [前 25 CSV](results/tables/v3_clean/top25_clean_parental_triage.csv) · [筛选去留清单](results/tables/v3_clean/screen_inventory.csv)
- [数据来源与上游复现命令](REPRODUCIBILITY.md) · [历史 R4 验证报告](docs/R4_验证报告.md) · [封存文件与验证命令](PROJECT_INDEX.md)
- [命令行查询工具](scripts/query_target.py) 与 [离线报告](results/tables/r4/top25_interactive_report.html) 使用历史 R4 排名。v3 的排名以主表中的 `Core` 和 `Global` 列为准，前 25 名的 IUIS 复核路径见 [v3 分诊表](docs/V3_仅亲本Top25分诊总表.md)。

## 许可

项目代码与自行生成的汇总结果采用 [MIT 许可证](LICENSE)。第三方数据的使用和引用遵循各数据源的许可条款。
