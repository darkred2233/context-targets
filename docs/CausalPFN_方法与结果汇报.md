# CausalPFN 在肿瘤免疫临床队列中的方法原理、变量定义与实验结果汇报

> **汇报定位**：在 Context-Targets 项目中，已发表的预训练因果基础模型 **CausalPFN**（NeurIPS 2025）作为**患者层面的临床敏感性估计器**，用于检验在随机对照临床试验（CheckMate 025，晚期肾透明细胞癌，*n* = 250）中，基于治疗前转录组与临床基线特征能否稳定识别免疫治疗（Nivolumab）相对靶向对照药（Everolimus）的个体化生存获益差异（HTE / CATE）。

---

## 一、核心问题与整体设计

传统单药免疫治疗队列（如 IMvigor210、Liu 2019 等）缺乏对照治疗臂，只能区分**预后（prognostic）**而无法识别**治疗获益预测（predictive）**。为此，本项目在随机对照试验 **CheckMate 025** 的 RNA-seq 子集上设计了“先半合成校准（**C0**），再真实结局验证（**C1 Step 7**）”的两阶段评估流程：

1. **阶段 C0（半合成模拟基准，已知真值）**：保留 CheckMate 025 真实的 250 例基线特征矩阵 $X$，人为模拟随机化分组与 4 种不同机制的生存数据（含右删失），对比 CausalPFN 与另外 5 种因果/统计学习器在 **小样本（*n* = 250）+ 生存删失** 条件下的估计误差（PEHE）和异质性检出率（BLP）。
2. **阶段 C1（真实临床结局拆分验证）**：将 CausalPFN 应用于 CheckMate 025 真实总生存（OS）数据，在 10 次分层 2 折交叉拟合中与预设线性交互模型并排比较，评估模型能否在未见过样本上稳定识别出更受益于 Nivolumab 的患者亚群。

---

## 二、CausalPFN 中的 X、T、Y 变量精确定义

在因果推断框架下，我们的估计目标为条件平均处理效应（CATE）：

$$\tau(x) = \mathbb{E}\big[Y(1) - Y(0) \mid X = x\big]$$

项目中输入给 CausalPFN（`est.fit(X, T, Y)` 及 `est.estimate_cate(X_eval)`）的三类变量定义如下：

### 1. 协变量 $X \in \mathbb{R}^8$（8 项治疗前基线特征）

来自 Braun 等（*Nature Medicine* 2020）附表中的 CheckMate 025 RNA-seq 子集（严格剔除了无对照臂的 CM-009 / CM-010 研究共 61 例，确保随机对照结构完整，共 **250 例**患者）。

- **防泄漏构造**：全部 5 项转录组特征均在**不查看结局、不区分治疗臂**的前提下，在 250 例 CM-025 样本内统一做基因跨样本 Z 标准化后求均并再次 Z 标准化。
- **入模预处理**：8 项特征在送入 CausalPFN 及所有对比模型前，统一做列级标准化（均值 0、标准差 1，`ddof=0`），并转为 `float32`。

| 序号 | 变量名（代码字段） | 类型 | 具体定义与基因组成 / 编码方式 | 生物学或临床含义 |
|---:|---|---|---|---|
| 1 | `cd8` | 转录组 | `CD8A, CD8B, CD3D, CD3E, CD3G`（5 基因均值 Z 分数） | CD8+ T 细胞浸润水平（预设主标志物） |
| 2 | `nk` | 转录组 | `NCR1, NCR3, KLRF1, KLRC1, KLRC2, XCL1, XCL2, KIR2DL4`（8 基因均值 Z 分数） | NK 细胞浸润水平 |
| 3 | `mhc_resid` | 转录组 | `B2M, HLA-A, HLA-B, HLA-C`（4 基因评分）对 `PTPRC`（泛白细胞）与 `cd8` 做线性回归后的**标准化残差** | 去除免疫浸润共线性后的肿瘤侧 MHC-I 抗原呈递水平 |
| 4 | `ctl_ifn` | 转录组 | `CD8A, CD8B, GZMB, PRF1, IFNG, CXCL9, CXCL10, STAT1, IRF1, NKG7`（10 基因均值 Z 分数） | 细胞毒 T 细胞 / IFN-γ 效应炎症通路活性 |
| 5 | `emt` | 转录组 | 间质评分（`VIM, ZEB1, SNAI2, FN1, CDH2, TWIST1`）减去上皮评分（`CDH1, EPCAM, KRT8, KRT18`）后 Z 标准化 | 上皮–间质转化（与免疫排斥/预后相关） |
| 6 | `age_z` | 临床基线 | 患者基线年龄 Z 标准化（缺失值填补为 0） | 年龄预后因素 |
| 7 | `mskcc_int` | 临床基线 | MSKCC 预后风险分层：Favorable = `0`、Intermediate = `1`、Poor = `2`（入模前统一 Z 标准化） | CheckMate 025 试验的随机化分层因素 |
| 8 | `prior_tx` | 临床基线 | 既往抗血管靶向系统治疗线数（`Number_of_Prior_Therapies`） | 既往治疗负担 |

> **注**：在 RNA-seq 子集（约占 CM-025 全体随机患者的 31%）中，部分基线协变量在两臂间存在一定抽样失衡，其中 `emt` 的标准化均值差 $|\text{SMD}|$ 最大，为 **0.329**，其余特征 $|\text{SMD}|$ 介于 0.051 至 0.174。

---

### 2. 处理变量 $T \in \{0, 1\}$（代码中记为 `w` / `nivo`）

- **在真实临床验证（C1）中**：
  - **$T = 1$**：**Nivolumab**（PD-1 免疫检查点抑制剂，*n* = 120 例，死亡 83 例，中位 OS = **27.7 个月**，24 个月 RMST = **18.19 个月**）。
  - **$T = 0$**：**Everolimus**（mTOR 抑制剂对照组，*n* = 130 例，死亡 108 例，中位 OS = **19.7 个月**，24 个月 RMST = **16.22 个月**）。
- **在半合成模拟（C0）中**：
  - 保留真实的 250 例特征矩阵 $X$，每次重复独立按 $T_i \sim \text{Bernoulli}(0.5)$ 随机分配处理组，模拟理想 1:1 随机对照试验。

![CheckMate 025 两臂总生存曲线（Kaplan-Meier）](../results/figures/causal/S-C1a_cm025_km.png)

---

### 3. 结局变量 $Y \in \mathbb{R}$（如何将删失生存数据转化为连续结局）

#### 核心难点
CausalPFN 原生处理**连续型、无删失**的结局变量 $Y$，而临床试验的总生存期数据 $(T_{\text{obs}}, \delta)$ 存在右删失（部分患者随访结束时仍存活）。直接丢弃删失患者会引入严重选择偏倚。

#### 解决方案：Andersen 留一法 RMST 伪观测值（Pseudo-observations）
1. **确定截断时间窗 $h = 24$ 个月**：预注册规则要求两臂在时间窗终点仍在险比例均 $\ge 10\%$；实测 24 个月时 Nivolumab 为 48.3%、Everolimus 为 40.8%，故锁定 $h = 24$ 个月。
2. **分臂计算留一法伪观测值**（允许两臂删失分布不同）：
   在每个治疗臂 $a \in \{0, 1\}$ 内部，先用 Kaplan-Meier 曲线计算该臂 0–24 个月的限制性平均生存时间（RMST）：
   $$\hat{\theta}_a = \int_0^{24} \hat{S}_a(t)\,dt$$
   再计算剔除第 $i$ 例患者后的留一法 RMST $\hat{\theta}_{a,(-i)}$，构造该患者的连续伪观测值：
   $$Y_i = n_a \hat{\theta}_a - (n_a - 1)\hat{\theta}_{a,(-i)}$$
3. **统计性质与物理意义**：
   - 在删失与协变量 $X$ 独立的假设下，$\mathbb{E}[Y_i \mid X_i, T_i = a] \approx \mathbb{E}[\min(T_{\text{surv}}, 24) \mid X_i, T_i = a]$；
   - 因此，CausalPFN 预测出的 $\hat{\tau}(X_i)$ 具有极其直观的临床单位：**“在随机化后的前 24 个月内，接受 Nivolumab 相比 Everolimus 预计多存活的月数”**。
4. **严格防泄漏实现**：在交叉拟合的每一折中，**训练集 `tr` 与验证集 `ev` 各自独立计算 RMST 伪观测值**，防止验证集生存曲线信息渗入训练结局 $Y$。

---

## 三、CausalPFN 方法原理与评估框架

### 1. CausalPFN 的核心思想
- **先验数据拟合网络（Prior-Data Fitted Network, PFN）**：CausalPFN（Balazadeh 等，NeurIPS 2025）并不在目标临床数据上从头训练参数或迭代梯度，而是预先在海量由结构因果模型（SCM）生成的合成因果任务上训练了一个基于 Transformer 的上下文学习（In-Context Learning, ICL）网络。
- **上下文推理**：预测时，将当前折的训练样本 $(X_{\text{tr}}, T_{\text{tr}}, Y_{\text{tr}})$ 与待预测样本特征 $X_{\text{ev}}$ 打包输入冻结权重的预训练网络，经一次前向传播直接输出条件处理效应的近似后验均值 $\hat{\tau}(X_{\text{ev}})$。
- **本项目实现细节**：使用官方开源检查点 `causalpfn_v0.pt`（通过 SHA-256 哈希严格校验权重完整性，CPU 单线程推理，`fit()` 时重置训练上下文与缩放参数，确保各折与各次重复完全独立）。

### 2. 对比基线与交叉拟合流程
采用**分层 2 折交叉拟合（Stratified 2-Fold Cross-Fitting）**，所有方法在完全相同的 $(X_{\text{tr}}, T_{\text{tr}}, Y_{\text{tr}})$ 上拟合，在未见过的验证半样本 $X_{\text{ev}}$ 上输出 $\hat{\tau}(X_{\text{ev}})$：

| 方法名称 | 原理简述 |
|---|---|
| `cd8_interaction` | 预设单标志物线性模型：$Y \sim 1 + X + T + T \cdot X_{\text{cd8}}$（直接检验主假设） |
| `linear_interaction` | 全特征线性交互模型：$Y \sim 1 + X + T + T \cdot X$（8 个协变量全部加入交互项） |
| `t_learner_gbm` | 分别在 $T=1$ 与 $T=0$ 臂拟合正则化梯度提升树（`HistGradientBoostingRegressor`）再相减 |
| `dr_learner_gbm` | Kennedy 双稳健学习器：折内用 5 折交叉拟合构造 AIPW 伪分数再用树模型回归 |
| `causal_forest_dml` | `econml` 正交化因果森林（`Ridge` 拟合结局，`DummyClassifier` 对应随机化倾向得分，200 棵树） |
| **`causalpfn`** | 预训练上下文学习因果基础模型（`CATEEstimator`，冻结权重 `causalpfn_v0.pt`） |

### 3. 三项核心评估指标
在验证半样本 `ev` 上，利用训练集拟合的 Ridge 回归结果 $\hat{\mu}_0, \hat{\mu}_1$ 与已知的随机化倾向得分（$e = 0.5$），构造无偏双稳健评分：

$$\Gamma_i = \hat{\mu}_1(X_i) - \hat{\mu}_0(X_i) + 2 T_i\big(Y_i - \hat{\mu}_1(X_i)\big) - 2(1 - T_i)\big(Y_i - \hat{\mu}_0(X_i)\big)$$

1. **PEHE（仅 C0 半合成模拟可算）**：个体估计值与已知真值 $\tau_i$ 的均方根误差 $\sqrt{\frac{1}{n}\sum (\hat{\tau}_i - \tau_i)^2}$（单位：月，越小越好）。
2. **BLP（Best Linear Predictor）异质性斜率检验**：在独立半样本 `ev` 上做异方差稳健 OLS 回归 $\Gamma_i \sim \beta_0 + \beta_1(\hat{\tau}_i - \bar{\hat{\tau}})$，单侧检验 $H_1: \beta_1 > 0$。斜率显著大于 0 说明捕获了真实异质性，接近 1 表示校准良好。
3. **AUTOC（Area Under the TOC Curve，用于 C1 真实结局）**：按 $\hat{\tau}_i$ 从高到低对患者排序，计算 Top-$q$ 比例高优先患者的平均 $\Gamma$ 相对全体均值之差曲线下的面积（截断网格 $q \in [0.05, 1.0]$），用 1,000 次 bootstrap 估计标准误做单侧检验。10 次随机拆分的 $p$ 值采用保守聚合规则：$p_{\text{agg}} = \min\big(1,\, 2 \cdot \text{median}(p_r)\big)$。

---

## 四、实验结果与解读

![CausalPFN 在 C0 半合成模拟与 C1 CheckMate 025 真实拆分中的表现总览](../results/figures/causal/causalpfn_benchmark_and_cm025.png)

### 1. 实验 C0：半合成模拟校准（4 场景 × 100 次重复 × 6 方法 = 2,400 次评价）

4 种模拟场景均基于指数风险率 $r_0 = \exp(\text{prog})/22$、$r_1 = r_0 \exp(\text{logHR})$ 与均匀删失 $C \sim \text{Uniform}(12, 72)$：
- **S1 零异质性（强预后/无修饰）**：$\text{prog} = 0.5 X_{\text{cd8}} + 0.3 X_{\text{emt}}$，$\text{logHR} = 0$（确保在 RMST 加性尺度上真实异质性严格为 0，用于检验假阳性率）。
- **S2 线性 CD8 修饰**：$\text{prog} = 0.3 X_{\text{emt}}$，$\text{logHR} = -0.3 - 0.4 X_{\text{cd8}}$。
- **S3 非线性双阈值**：$\text{prog} = 0.3 X_{\text{emt}}$，$\text{logHR} = -0.2 - 0.8 \cdot \mathbb{I}(X_{\text{mhc\_resid}} < -0.43 \land X_{\text{nk}} > 0.43)$（模拟“低 MHC-I 且高 NK”非线性交互）。
- **S4 预后+修饰双作用**：$\text{prog} = 0.5 X_{\text{cd8}}$，$\text{logHR} = -0.3 - 0.4 X_{\text{cd8}}$。

| 模拟场景 | 方法 | 平均 PEHE（月 ↓） | ATE 偏倚（月） | 与真值 Spearman $\rho$ | BLP 中位斜率 | BLP 检出率（S1 为假阳性） |
|---|---|---:|---:|---:|---:|---:|
| **S1 零异质性** | `causal_forest_dml` | **1.88** | −0.058 | — | 0.207 | 5% |
| | `cd8_interaction` | 1.98 | −0.043 | — | 0.003 | 8% |
| | **`causalpfn`** | **2.74** | +0.094 | — | 0.087 | **6%** |
| | `linear_interaction` | 4.76 | −0.030 | — | −0.008 | 7% |
| | `t_learner_gbm` | 6.94 | −0.138 | — | −0.023 | 2% |
| | `dr_learner_gbm` | 9.00 | −0.145 | — | −0.039 | 3% |
| **S2 线性 CD8** | `cd8_interaction` | **2.13** | +0.016 | **0.731** | 0.735 | **39%** |
| | `causal_forest_dml` | 2.50 | +0.061 | 0.434 | 1.096 | 19% |
| | **`causalpfn`** | **3.05** | −0.056 | 0.367 | 0.410 | **19%** |
| | `linear_interaction` | 4.83 | +0.031 | 0.399 | 0.221 | 21% |
| | `t_learner_gbm` | 7.12 | −0.101 | 0.254 | 0.052 | 10% |
| | `dr_learner_gbm` | 9.10 | −0.001 | 0.215 | 0.029 | 9% |
| **S3 非线性阈值** | `causal_forest_dml` | **2.26** | +0.039 | 0.121 | 0.244 | 6% |
| | `cd8_interaction` | 2.55 | +0.025 | 0.013 | 0.000 | 2% |
| | **`causalpfn`** | **2.84** | −0.069 | 0.112 | 0.156 | **3%** |
| | `linear_interaction` | 5.03 | +0.029 | 0.093 | 0.004 | 7% |
| | `t_learner_gbm` | 7.19 | −0.137 | 0.068 | −0.006 | 5% |
| | `dr_learner_gbm` | 9.23 | −0.024 | 0.055 | −0.015 | 3% |
| **S4 预后+修饰** | `cd8_interaction` | **2.06** | −0.127 | **0.804** | 0.899 | **45%** |
| | `causal_forest_dml` | 2.55 | −0.110 | 0.468 | 1.249 | 29% |
| | **`causalpfn`** | **2.82** | −0.197 | 0.491 | 0.515 | **23%** |
| | `linear_interaction` | 4.85 | −0.110 | 0.426 | 0.220 | 22% |
| | `t_learner_gbm` | 7.08 | −0.231 | 0.297 | 0.077 | 11% |
| | `dr_learner_gbm` | 9.16 | −0.209 | 0.231 | 0.047 | 9% |

**C0 核心发现**：
1. **小样本抗过拟合能力明显优于通用树模型与全交互线性回归**：在 *n* = 250、每折训练集仅 125 人的极小样本条件下，常规机器学习学习器（T-learner GBM PEHE ~7.0 月、DR-learner GBM ~9.1 月）和 8 维全线性交互（~4.8 月）方差急剧膨胀；CausalPFN 依托预训练先验将 PEHE 稳定控制在 **2.74–3.05 月**，同时在 S1 零场景下保持了良好的假阳性控制（**6%**，接近名义 5%）。
2. **明确了适用边界**：当真实机制集中在预设的单标志物（S2 / S4）时，CausalPFN 仍弱于低自由度的预设单交互模型（PEHE 2.06–2.13 月，检出率 39%–45%）以及正交化因果森林（2.50–2.55 月）；而在复杂的非线性双阈值场景（S3）中，受限于样本量与生存删失噪声，所有六种方法检出率均仅 2%–7%，说明 *n* = 250 样本对高阶非线性亚群交互天然功效不足。

---

### 2. 实验 C1：CheckMate 025 真实结局验证（10 次分层 2 折拆分）

在真实 CheckMate 025 结局中，先以传统分组/交互模型提供参照：虽然高 CD8 三分位组内 Nivolumab 的 24 月 RMST 获益差为 +3.81 个月（95% CI 未跨零），但连续 CD8 × 治疗交互检验均未达显著（Cox OS 交互 HR = **1.008**, 95% CI 0.728–1.396, *p* = 0.962；24 月 RMST 交互 = **+1.24 月/SD**, 95% CI −0.50 至 +2.99, *p* = 0.163；外部 JAVELIN 726 例 PFS 交互 HR = **0.868**, *p* = 0.187）。

![CheckMate 025 基线 CD8 三分位内的 24 月 RMST 治疗获益差](../results/figures/causal/S-C1b_cd8_tertiles.png)

在此背景下，10 次独立 2 折拆分（每次折内独立重算 RMST 伪观测值，在验证半样本上评估 BLP 与 AUTOC）的结果汇总如下：

| 估计器 | 中位 BLP 斜率 | 单次拆分中位 BLP *p* | 保守聚合 BLP *p* | 中位 AUTOC（月） | 单次拆分中位 AUTOC *p* | 保守聚合 AUTOC *p* |
|---|---:|---:|---:|---:|---:|---:|
| **`causalpfn`** | **−0.143** | 0.584 | **1.000** | **−0.358** | 0.627 | **1.000** |
| `linear_interaction` | +0.108 | 0.396 | 0.792 | +0.335 | 0.389 | 0.778 |
| `cd8_interaction` | +1.015 | 0.134 | 0.267 | +1.431 | 0.108 | 0.216 |

同时，作为另一项独立交叉核验，R 语言 `grf` 因果生存森林（Causal Survival Forest）在 20 次独立半样本拆分中估计的全人群 24 月 ATE 为 +1.96 月（SE = 0.97），但异质性排序 AUTOC 的中位 *z* 值仅为 **−0.125**（CD8 排序为 0.687），均远低于预注册判据 1.645。

**C1 核心结论**：在真实 CheckMate 025 队列中，无论是 CausalPFN、因果生存森林还是线性交互模型，**均未能稳定区分出治疗获益显著更高的患者亚群**。这与 C0 的功效模拟相互印证——在 *n* = 250 的 RNA-seq 子集规模下，现有 8 项基线特征尚不足以支撑个体化的精准选药推断。

---

*数据与代码溯源*：协变量构建见 `scripts/11_causal_c1_cm025_prepare.py`，RMST 伪观测值与 BLP/AUTOC 实现见 `scripts/causal_utils.py`，CausalPFN 与 5 种基线封装见 `scripts/causal_learners.py`，C0 模拟与 C1 拆分验证分别见 `scripts/10_causal_c0_semisynthetic.py` 与 `scripts/11b_causal_c1_cm025_analysis.py`。
