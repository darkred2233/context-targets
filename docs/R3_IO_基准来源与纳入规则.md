# R3 免疫肿瘤学靶点参考集

参考集由逐条注明来源的 [证据台账](r3_io_benchmark_evidence.tsv) 生成。遴选时使用临床注册条目、原始论文和审批资料，基因标签和独立性判定在读取 R3 评价结果前完成。命令 `python scripts/21a_curate_io_target_benchmark.py` 生成 `data_raw/reference/io_target_benchmark_v1.csv`，打印基因数及产物 SHA-256。

| 分组 | 唯一基因数 | 有独立证据的基因数 | 纳入依据 |
| --- | ---: | ---: | --- |
| Pos-Clinical | 52 | 40 | 有明确直接靶点的免疫调节干预，或作为癌症免疫治疗联合方案的靶向试验。 |
| Pos-Preclinical | 38 | 35 | 具有体内抗肿瘤免疫或治疗增敏支持的靶点，记录干预细胞、方向和 T 细胞依赖证据。 |
| Neg-Risk | 24 | 19 | 临床耐药、实验免疫逃逸或人类遗传免疫缺陷，按证据类型分层。 |

## 判定口径

- 临床条目按引证的免疫肿瘤试验分期。`Approved` 额外要求引证药物已有美国 FDA 肿瘤适应证，适应证可以与台账试验不同。未证实疗效及终止的项目依原有临床探索记录纳入。`Pos-Clinical` 衡量临床开发过的靶点是否被门控拦截，疗效和拦截合理性需逐条结合细胞类型及干预方式。例如 IDO1 的 III 期联合治疗未显示附加获益，SOCS1 临床证据来自工程化 TIL。 [ECHO-301](https://pubmed.ncbi.nlm.nih.gov/31221619/) · [SOCS1 TIL 试验](https://clinicaltrials.gov/study/NCT06237881) · [Opdualag 审批资料](https://www.fda.gov/drugs/drug-trials-snapshots/drug-trials-snapshot-opdualag)
- 试验药物有明确多个直接靶点时分别记基因，保留药物作用范围。抗体介导的细胞耗竭、免疫细胞内失活以及肿瘤细胞失活分别标注。合并干预的体内证据另记在备注中，DGKA 与 DGKZ 的联合效应归因未解，因此保留在全参考集并将两者标为 `Unknown`。 [ABBV-CLS-484 作用机制](https://pubmed.ncbi.nlm.nih.gov/37794185/) · [CDK4/6 联合试验](https://clinicaltrials.gov/study/NCT02779751) · [DGK 联合失活研究](https://pubmed.ncbi.nlm.nih.gov/40207199/)
- `True` 表示可定位到 18 项核心研究之前的试验或可核查的独立发现或验证路线。`False` 表示直接引证核心研究，或该条证据沿袭核心发现。`Unknown` 表示来源关联或个体靶点归因尚未厘清，独立子集排除这些条目。同一基因可保留不同层级的证据，例如 BIRC2 的试验起源与后续遗传学验证分别判断。用于单独评估的外部筛选应排除任何已被本台账使用的数据及论文。 [Birinapant 注册](https://clinicaltrials.gov/study/NCT02587962) · [核心 TNF 敏感性研究](https://pubmed.ncbi.nlm.nih.gov/31303383/) · [外部 BIRC2 验证](https://pubmed.ncbi.nlm.nih.gov/35926468/)
- 以基因为评价单位时，按分组去重，冻结的基准分母另报训练覆盖。未标为阳性的基因可作基因组富集背景，真正的风险对照来自 `Neg-Risk`。患者遗传免疫缺陷、单例获得性耐药及直接实验对照的证据范围各异。TAPBP 保留为多缺陷复发案例中的机制对照。 [JAK1/JAK2/B2M 获得性耐药](https://pubmed.ncbi.nlm.nih.gov/27433843/) · [TAPBP 复发案例](https://pubmed.ncbi.nlm.nih.gov/26381407/) · [ZAP70 遗传缺陷](https://pubmed.ncbi.nlm.nih.gov/8124727/)
- T2 的 D4 使用药物数据库和临床阶段，与本参考集的临床发现标签可能共享证据。除完整面板外，需要关注去 D4 及独立的仅临床前子集。研究来源独立性与训练特征的证据独立性是不同维度。
