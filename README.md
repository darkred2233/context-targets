# Context-Targets | 免疫筛选的跨研究迁移与风险分诊

**v3 仅亲本主分析 · 2026-12-13**　[研究主稿](docs/Context-Targets_研究主稿.md) · [Core 前 25 分诊表](docs/V3_仅亲本Top25分诊总表.md) · [主图](results/figures/v3_clean/) · [结果表](results/tables/v3_clean/) · [项目索引](PROJECT_INDEX.md)

这个项目研究三个问题。公开免疫 CRISPR 筛选能分辨多少环境差异？一种排序换到其他研究后能保留多少信号？在相同复核名额下，各预警规则能找回多少已知风险，又会标记多少临床参考基因？

## 主要结果

- **统一实验背景后，反转候选减少。** 在 18 项研究的 63 条肿瘤核心筛选中剔除 Lawson 4 条指定敲除背景，59 条合并为 47 臂。固定原活跃集时环境方差份额从 1.321% 变为 0.233%，重新选择活跃集为 0.327%。六环境 16,432 个候选中，双向反转从 135 个减至 65 个，416 个基因的 Max-Z 预警改变。[前后对照](results/tables/v3_clean/parental_vs_mixed_audit.csv)
- **按研究等权的 Core 用于展示，按臂汇总的 Global 并列报告。** 两者均只用肿瘤读数，T 细胞和遗传风险另列。38 臂严格留出中，预警组与未预警组的研究等权反向率为 35.22% 和 4.75%，仅覆盖 23 个去重预警基因。[留出结果](results/tables/v3_clean/loso_alarm_by_study.csv)
- **外部复核受覆盖率和研究构成影响。** P0 五项研究已开盲。按可测位置计算，Global、Core 和 RRA 的前 100 净命中率分别为 26.72%、25.05% 和 20.72%。按计划名额计算，分别为 15.58%、16.64% 和 17.28%。该比较只作描述。[两种分母](results/tables/v3_clean/p0_summary.csv) · [全部留一和留二](results/tables/v3_clean/p0_descriptive_and_leave_k_out.csv)
- **相同 459 个复核名额下存在召回与标记的取舍。** Max-Z、Global 耐受端、跨环境标准差分别召回 8、4、9 个独立肿瘤风险参考基因（共 10 个），同时在 17 个对齐且独立的临床参考基因中标记 0、0、4 个。临床开发记录不能证明疗效，初筛无警报也不能证明安全。[等预算比较](results/tables/v3_clean/equal_budget_protection_vs_recall.csv)
- **新增证据稀疏。** 现代 Core 命中 14 个阳性，全部来自 R3。2022 来源回放中，18 个新增收录和其中 3 个无早期检索信号的阳性均未进入前 100。随机零命中概率为 89.23% 和 98.12%。[独立标签](results/tables/v3_clean/independent_risk_and_positive_audit.csv) · [时间回放](results/tables/v3_clean/temporal_replay_null_audit.csv)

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
python scripts/test_r4_patch.py -v
```

44 重算主表、方差、配对、严格留出及 2022 年回放排名。45 评估独立标签、等预算、时间随机基准与 P0。46 导出分诊表，47 输出六张 PNG 和 PDF。最后四条检查 v3 与历史版本。v3 使用事后修订规则，不能恢复 P0 的盲态。

## 版本与历史资源

- [v3 主表](results/tables/v3_clean/discover_clean_parental.csv) · [前 25 CSV](results/tables/v3_clean/top25_clean_parental_triage.csv) · [筛选去留清单](results/tables/v3_clean/screen_inventory.csv)
- [数据来源与上游复现命令](REPRODUCIBILITY.md) · [历史 R4 验证报告](docs/R4_验证报告.md) · [封存文件与验证命令](PROJECT_INDEX.md)
- [命令行查询工具](scripts/query_target.py) 与 [离线报告](results/tables/r4/top25_interactive_report.html) 使用历史 R4 排名。v3 的排名以主表中的 `Core` 和 `Global` 列为准，前 25 名的 IUIS 复核路径见 [v3 分诊表](docs/V3_仅亲本Top25分诊总表.md)。

## 许可

项目代码与自行生成的汇总结果采用 [MIT 许可证](LICENSE)。第三方数据的使用和引用遵循各数据源的许可条款。
