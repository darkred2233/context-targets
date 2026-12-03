"""Reconcile analysis tables, verify endpoints and render the human-readable report."""

from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from openpyxl import load_workbook
from immune_audit_common import ROOT, OUT, save
from scipy import stats

REPORT = ROOT / "docs/免疫环境实验结果_2026-12-01.md"


def read(name):
    return pd.read_csv(OUT / (name + ".csv"))


def md(df, n=3):
    def fmt(v):
        if pd.isna(v):
            return "—"
        if isinstance(v, (float, np.floating)) and not v.is_integer():
            return (
                f"{v:.6f}".rstrip("0")
                if 0 < abs(v) < 0.001
                else f"{v:.{n}f}".rstrip("0").rstrip(".")
            )
        if isinstance(v, (int, np.integer, float, np.floating)):
            return str(int(v))
        return str(v)

    return df.map(fmt).to_markdown(index=False, disable_numparse=True)


def table(df, columns, labels, n=3):
    return md(df[columns].set_axis(labels, axis=1), n)


def link(file, label):
    return f"[{label}](../results/tables/december_audit/{file})"


def main():
    qc = pd.read_csv(ROOT / "results/tables/module1/m1_screen_qc_audit_102.csv")
    core = qc.query("qc_tier=='CORE_GENOMEWIDE'")
    cc = core.query("perturbation_side=='Cancer_Cell'")
    strict = cc[cc.frac_neg.between(0.4, 0.6) & cc.n_genes.ge(15000)]
    raw = read("icraft_qc")
    added = raw.query("reason=='admit'")
    assert set("ICRAFT_" + added.icraftId) == set(
        cc[cc.screen_id.str.startswith("ICRAFT_")].screen_id
    )
    src = pd.read_csv(
        ROOT / "data_raw/crispr_immune/loso_expansion/ICRAFT/getGeneSummary.csv"
    )
    for row in added.itertuples():
        f = ROOT / f"data_raw/crispr_immune/loso_expansion/ICRAFT/{row.icraftId}.tsv.gz"
        assert (
            row.sha256 == hashlib.sha256(f.read_bytes()).hexdigest()
            and row.n >= 15000
            and 0.4 <= row.frac_neg <= 0.6
        )
    arms = read("m2_arms")
    train = read("m2_training")
    ctx = read("m2_context")
    fold = arms[arms.fold.eq("strict")]
    tr = train[train.fold.eq("strict")]
    for r in tr.itertuples():
        keys = [k.split("__") for k in r.train_ids.split("|")]
        assert all(k[1] != r.study and k[2] != r.model for k in keys)
    assert not arms.duplicated(["fold", "arm", "method"]).any()
    assert np.allclose(arms.u2, arms.top50_hit_rate - 2 * arms.top50_backfire_rate)
    nu = read("m1_null")
    mf = read("m1_flip_genes")
    assert len(mf) == nu.query("universe=='non_pan' and t==2.5").observed.item()
    for r in nu.dropna(subset=["efdr"]).itertuples():
        assert abs(r.efdr - r.median / r.observed) < 1e-8
    for r in read("m4_cohorts").itertuples():
        assert abs(r.resid_cd45) < 0.05
    models = read("m4_models")
    patients = read("m4_patients")
    assert not patients.duplicated(["cohort", "patient_id"]).any()
    for row in models.query("group=='all' and term=='interaction'").itertuples():
        v = patients.dropna(subset=[row.exposure])
        v = (
            v[v.os_event.notna() & v.os_time_days.gt(0)]
            if row.model == "OS"
            else v[v.response_bin.notna()]
        )
        assert len(v) == row.n
    diff = fold.pivot(
        index=["study", "context", "arm"], columns="method", values="top50_mean_z"
    ).reset_index()
    diff["delta"] = diff.Het_EB - diff.Global_Immune_Avg
    diff["all_arms"] = 1
    fit = smf.mixedlm(
        "delta ~ 1",
        diff,
        groups="all_arms",
        re_formula="0",
        vc_formula={"context": "0+C(context)", "study": "0+C(study)"},
    ).fit(reml=True)
    lmm = read("m2_lmm")
    lm = lmm.iloc[0]
    assert fit.converged and np.allclose(
        [fit.fe_params.iloc[0], *fit.vcomp, fit.scale],
        [lm.beta, lm.context_var, lm.study_var, lm.error_var],
        atol=3e-4,
    )
    save(
        [
            dict(
                beta=fit.fe_params.iloc[0],
                context_var=fit.vcomp[0],
                study_var=fit.vcomp[1],
                error_var=fit.scale,
                converged=fit.converged,
            )
        ],
        "m2_statsmodels_check.csv",
    )

    def tiers(file):
        d = pd.read_csv(ROOT / ("results/tables/module4/" + file + ".csv"))
        return np.bincount(
            np.where(
                d.Safety_Tier.eq("RED_FRIENDLY_FIRE_MINE"),
                2,
                np.where(d.pharmacology_class.eq("Selective_Direct_Inhibitor"), 0, 1),
            ),
            minlength=3,
        )

    drug = tiers("m4_master_4layer_drug_roadmap")
    fig = tiers("m4_icb_refractory_targetable_population")
    tier = pd.DataFrame(
        {
            "分层": ["选择性直接抑制剂", "多靶点或共靶风险", "靶点本身有 T 细胞风险"],
            "主表条目": drug,
            "图 6D 条目": fig,
        }
    )
    save(tier, "m4_drug_tiers.csv")
    path = next(
        (ROOT / "data_raw/crispr_immune/loso_expansion/Gut_2024_ADCY7").glob("*.xlsx")
    )
    wb = load_workbook(path, read_only=True)
    gut = []
    for s in wb.worksheets[:2]:
        vals = list(s.iter_rows(min_row=3, max_col=1, values_only=True))
        gut.append(
            dict(
                sheet=s.title,
                data_rows=sum(x[0] is not None for x in vals),
                distinct_genes=len({x[0] for x in vals if x[0]}),
                status="TARGETED_VALIDATION_PANEL",
            )
        )
    save(gut, "gut_panel.csv")
    wb.close()
    comp = read("m2_paired")
    sig = read("m1_direction")
    rep = read("m1_replication")
    sc = read("m4_sc")

    def contrast(df, metric, c):
        return df.query("fold=='strict' and metric==@metric and comp==@c").iloc[0]

    pro = contrast(comp, "top50_mean_z", "Global_Immune_Avg")
    risk = contrast(comp, "top50_backfire_rate", "Standard_Kolde_RRA")
    mainnull = nu.query("universe=='non_pan' and t==2.5").iloc[0]
    dire = sig.query("mode=='internal' and study=='ANY'").iloc[0]
    report_title = "免疫环境依赖靶点研究 · 计算实验结果"
    summary = f"""扩充后共有 **{len(cc)} 条肿瘤侧核心筛选记录、{cc.study_id.nunique()} 项研究**。其中 {len(strict)} 条符合统一的覆盖度和符号比例门槛。严格留一研究验证（LOSO）覆盖 **{fold.arm.nunique()} 个测试臂、{fold.context.nunique()} 类环境**。主阈值 ±2.5 下检出 **{len(mf)} 个反转基因**，经验 FDR 为 **{mainnull.efdr:.1%}**。同研究配对方向一致 {int(dire.replicated)}/{len(mf)}，留出配对研究后为 8/19。Het-EB 相对全局均值的研究级平均 ΔZ 为 **{pro.study_delta:+.3f}**（双侧 Wilcoxon p={pro.wilcoxon:.4f}），相对 RRA 的反向命中率降低 **{-100*risk.study_delta:.2f} 个百分点**（p={risk.wilcoxon:.4f}）。在 5 类随机环境、10–50 项研究的模拟中，三个目标效应均未达到 80% 功效。六队列 MHC-I 表达残差与 NK/CD8 的交互检验中，OS p=0.279，客观应答 p=0.852。ChEMBL 主表三档分别为 {drug[0]}、{drug[1]}、{drug[2]} 条，图 6D 去重展示 {fig[0]}、{fig[1]}、{fig[2]} 条。"""
    chapters = [f"# {report_title}\n\n2026 年 12 月 1 日\n\n" + summary]

    def section(title, body):
        chapters.append("## " + title + "\n\n" + body.strip())

    admission = added.merge(src[["icraftId", "model"]], on="icraftId")
    section(
        "数据摸底与入库（Stage 0、3）",
        f"""ICRAFT 论文报告 558 个比较、90 项研究。本次官网下载目录实际返回 {len(src)} 条基因级记录，计数文件目录另有 80 条。下载表含处理/对照、PMID、模型和 MAGeCK 带符号 LFC；按基因符号取中位数，去除 ICRAFTCONTROL 等非靶向记录并在标准化前计算负值比例。研究按论文去重，同一来源的不同数据库标签也做去重。GitHub 仓库提供抓取和解析代码，Zenodo 检索未定位到对应的全量矩阵。来源见 [ICRAFT 数据门户](https://icraft.pku-genomics.org/#/download)、[原论文](https://pubmed.ncbi.nlm.nih.gov/40023158/)和[作者代码](https://github.com/zenglab-pku/ICRAFT_A20_paper)。

按项目可比的癌细胞侧处理与对照筛出 {raw.context.notna().sum()} 条候选，{len(added)} 条、{added.pmid.nunique()} 项新增研究入库，未达优先整库扩充的 10 项门槛。新增 CTL 臂按预设两组对照的中位方向核验；CD19 CAR-T 另核对抗原基因。原始 LFC 的处理减对照方向来自元数据，控制方向不一致的记录不靠翻转符号挽救。A375 使用慢性暴露第一轮，D10 使用 IFNGR1-KO 背景，代表模型内的附加异质性。以下列出每条录入记录。11 条新增筛选原始范围均跨零，最小值 −7.73，最大值 11.52。ICR512 按方案指定的三个增敏对照得到中位 Z=−0.585；旧 QC 表扩至九个增敏对照后为 +0.348，该臂的对照结论依赖面板。完整目录保留各条去向及待核内容。[逐条质控](../results/tables/december_audit/icraft_qc.csv)

{table(admission,['icraftId','pmid','model','context','n','frac_neg','res_z','sens_z'],['ICRAFT','PMID','模型','环境','基因数','负值比例','耐受对照 Z','增敏对照 Z'])}

- **Kearney 2018**。出版商分别列出 S1 原始数据、S2 穿孔素缺失 B16 OT-I、S3 常规 B16 OT-I、S4 MC38 OT-I。四个原始 XLSX 下载均返回 HTTP 403，因此未生成计划中的合并工作簿。针对同一论文的 ICRAFT 独立处理表，B16 常规 OT-I（ICR29）负值占 96.6%，MC38 OT-I+IgG（ICR34）为 90.8%；ICR41 为上清条件之间的 TNF 相关对比，负值占 46.9%。GSE112253 的样本注释是 RNA-seq。所取得的证据不足以把纯 TNF-α 加入跨研究 LOSO。[出版商附表目录](https://www.science.org/doi/10.1126/sciimmunol.aar3451) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112253)
- **Gut 2024**。S1/S2 去除说明行和列名后分别有 {gut[0]['data_rows']:,}、{gut[1]['data_rows']:,} 个数据行。按单标题行读取的 1,453 / 1,789 行包括列名。论文说明原始数据须申请，列出的 GEO 用于表达分析。已登记为外部靶向验证面板。[面板记录](../results/tables/december_audit/gut_panel.csv) · [原文](https://gut.bmj.com/content/74/1/128)
- **其他优先研究**。Singh 的 NALM6 已经通过 ICRAFT 单一 PMID 纳入。Arenas 使用获得性耐受模型、RNA-seq 和定点扰动；Zorea 将数据列为向作者申请；Oh 对外登记的 PRJEB73786 是 RNA-seq。三者本次均未取得可直接纳入的全基因组双向肿瘤杀伤对照。[Singh](https://doi.org/10.1158/2159-8290.CD-19-0813) · [Arenas](https://doi.org/10.1038/s41467-021-21445-4) · [Zorea](https://doi.org/10.1186/s13046-023-02680-7) · [Oh](https://doi.org/10.1186/s12943-024-02068-x)

全库逐条 QC 共 **{len(qc)}** 条，旧分级标记核心 **{len(core)}** 条，含肿瘤侧 {len(cc)} 条与免疫侧 {len(core)-len(cc)} 条。对全部核心重新施加原始符号和覆盖门槛后有 70 条，其中肿瘤侧 {len(strict)} 条。为直接比较原 10 项研究，主比较沿用旧核心分级并严格限制所有新增臂；统一门槛敏感性另剔除原有 Sheffer HT29 和 SW620（负值占 60.5%、68.5%）。本文的“研究”是独立论文计数，同一细胞系、重复测量和同一实验室发表多篇文章的情形均需另作区分。[全库 QC](../results/tables/module1/m1_screen_qc_audit_102.csv)""",
    )
    depl = read("m1_depletion")
    dtab = (
        depl.groupby("model")
        .agg(
            measured=("gene", "size"),
            extreme=("discovery_extreme", "sum"),
            opposite=("opposite_thresholds", "sum"),
        )
        .reset_index()
    )
    ntable = pd.concat(
        [read("baseline_m1_null").assign(version="扩充前"), nu.assign(version="扩充后")]
    )
    section(
        "方向反转与噪声（实验 1.1–1.3）",
        f"""五类发现环境沿用原定义，即 CAR-T、CTL、IFN-γ、TNF-α、体内 ICB。至少三个环境有测量才进入分析。按筛选记录对 DepMap 二维生长分数去除斜率 >0.05 的正相关，随后按原有模型和对照聚合，再做 MAD-Z。{int(read('m1_deconf').slope.gt(.05).sum())} 条核心或 NK 去除机制记录发生斜率校正。主口径排除已知 Chronos 中位数 ≤−0.6 的基因，仍有 {int(mainnull.missing_depmap):,} 个无该指标的基因。原始 10 项研究的兼容计算复得 631/4,830（13.1%）。

{table(ntable,['version','universe','t','genes','active','observed','median','efdr','p'],['数据','口径','阈值','基因数','活跃数','反转数','置换中位数','eFDR','置换 p'],5)}

legacy_raw 表示原始分数聚合，all 和 non_pan 表示去混杂后的全部及排除已知泛必需基因。置换在各环境独立打乱已测基因的标签，保留每列全部值、重尾和逐基因缺失格局，1,000 次单侧检验用加一校正。主口径 ±2.5 的零分布 95% 区间为 {mainnull.null025:.0f}–{mainnull.null975:.0f}，观察 {len(mf)}。按方案从 ±2 提至 ±2.5 后，eFDR 仍超过 0.15；214 是候选数，不能作为全部已验证数。eFDR 是零模型中位数与观察数的比值。[置换明细](../results/tables/december_audit/m1_permutations.csv) · [候选清单](../results/tables/december_audit/m1_flip_genes.csv)

前 50 名中仍有 PTBP1 和 DDX39B；二者 Chronos 中位数分别为 −0.525、−0.587，依预设阈值须保留。HIRA、MED12、PGK1 和 SNRPD3 已被排除。未按基因名额外删选。

两档主阈值均无一次置换达到观察值，单侧 p=1/1001≈0.000999。

**同环境重复与跨环境比较。** 同一行内的两种反转率使用相同的可测基因作分母。Lawson 6 株与 Dubrot 8 株各作 100 次半分；Sheffer 作三组两两比较，Pech 作一组重复对照。表列 ±2.5 的分拆中位数，比值为各次比值的中位数。反转率用百分比表示。重叠拆分不能当成独立重复；这些基线同时包含技术噪声和细胞模型间的真实差异。[双阈值逐次配对与精确检验](../results/tables/december_audit/m1_split_pairs.csv)

{md(read('m1_split_pairs').query("t==2.5").assign(within=lambda x:100*x.within,cross=lambda x:100*x.cross).groupby(['pair','study'])[['within','cross','ratio']].median().reset_index().set_axis(['跨环境配对','同环境对照','组内反转 %','跨环境反转 %','倍数'],axis=1))}

**同研究配对。** 对发现图谱中该环境对在 ±2.5 达到反转、且验证两臂均可测的基因，分别核验两个符号和两个阈值。Lawson RenCa 对照仅用亲本，Zhang D10、Freeman B16 保持同模型。内部图谱中，214 个发现里有 100 个在这些配对上可直接验证，71 个至少一次重现方向；分母取全部发现为 33.2%，取可验证者为 71.0%。预指定单侧二项检验 p=0.00447，重复使用发现数据会提高该比例，多次比较也改变“至少一次”的机会。移除被验证的整项研究重新发现后，19 个可验证基因中 8 个方向吻合（42.1%，p=0.0775；逐配对置换并合并基因的 p=1.00）。以验证两臂也必须跨越 ±2.5 衡量，内部为 2/214，留研究验证为 0/19。由此无法确认独立复现率高于随机期望。[方向核验](../results/tables/december_audit/m1_direction.csv) · [强阈值核验](../results/tables/december_audit/m1_replication.csv)

Dubrot NK 去除面板有匹配的 CT26、KPC，独立发现图谱缺少 NK 去除列，因此单列其机制证据。B2M 在 CT26 从 −9.09 移至 −4.57、KPC 从 −5.33 移至 −2.30；STAT1 分别从 −11.25 到 −1.60、从 −6.11 到 +1.91。两株均见效应减弱。下表列出 214 个候选在该靶向文库中的可测数量、其中体内发现分数达到 ±2.5 的数量，以及实测去除前后跨越双阈值的数量。单个通路的效应减弱与全表严格反转分别计数。[逐基因去除对照](../results/tables/december_audit/m1_depletion.csv)

{table(dtab,['model','measured','extreme','opposite'],['模型','配对可测候选','体内发现为极值','去除前后双阈值反转'])}

下表是 GPI 锚定合成六基因按模型等权的研究均值。Hagel 六个均为正，Lawson 六个均为负，Zhang 的方向混合，不能把结果推广到所有 CTL。[Dubrot 配对](../results/tables/december_audit/m1_mechanism_pairs.csv) · [逐模型 GPI](../results/tables/december_audit/m1_gpi.csv)

{md(read('m1_gpi').groupby(['study','gene']).z.mean().unstack().reset_index(),2)}""",
    )
    mm = fold.groupby("method").mean(numeric_only=True).reset_index()
    context = ctx.query("fold=='strict'").pivot(
        index="context", columns="method", values="top50_mean_z"
    )
    context["Het−Global"] = context.Het_EB - context.Global_Immune_Avg
    ca = tr.groupby("context")[["extreme_rho", "within_rho", "cai"]].mean()
    context = context.join(ca)
    px = []
    for ver, prefix in [
        ("扩充前", "baseline_"),
        ("扩充后", ""),
        ("全库统一门槛", "uniform_qc_"),
    ]:
        v = read(prefix + "m2_paired")
        w = v[
            ((v.metric == "top50_mean_z") & (v.comp == "Global_Immune_Avg"))
            | ((v.metric == "top50_backfire_rate") & (v.comp == "Standard_Kolde_RRA"))
        ].copy()
        if prefix:
            w = w[w.fold == "strict"]
        w["数据"] = ver
        px.append(w)
    section(
        "跨研究预测、异质性与功效（实验 2.1–2.4）",
        f"""在每个严格 LOSO 折同时剔除测试研究与同名细胞模型的全部臂，训练研究内先平衡模型。每折仅用训练数据计算目标环境、其余环境和全局分数，λ 固定为 2，单研究上限 0.75、多研究上限 0.90。六个比较方法共享该折可评价的非泛必需基因，经典 Top-50 按共同覆盖计算；高异质性 500 基因和其推荐前 50 在训练数据内选定，测试缺失不递补。测试臂等权结果如下，U1/U2 为命中比例分别减去 1 倍、2 倍反向比例。[逐臂预测指标](../results/tables/december_audit/m2_arms.csv) · [每折训练名单](../results/tables/december_audit/m2_training.csv)

{table(mm,['method','top50_mean_z','top50_hit_rate','top50_backfire_rate','auprc_z2','u1','u2'],['方法','Top-50 Z','命中率','反向率','AUPRC','U1','U2'])}

**高异质性及增量终点。** 其他环境均值与旧版 Global 的组成不同，只有 Other_contexts 的自身预测增量恒为零。恒定增量的 Spearman 和 Top-50 无定义；RRA 与 Z 量纲不同，仅报告可比较的秩指标与实际 Top-50 结局。两侧都减同一训练基线会引入共同项，Δ 相关需与原始相关和实际推荐命中一起解读。

{table(mm,['method','high_rho','high_top50_z','high_top50_backfire','delta_rho','delta_top50'],['方法','Top500 原始 ρ','组内 Top50 Z','组内反向率','增量 ρ','增量排序 Top50 ΔZ'])}

**按环境评估。** CTL 含 7 项研究、12 臂，CAR-T 为 6 项、8 臂，NK 为 4 项、6 臂，IFN-γ 为 2 项、2 臂，体内 WT 为 2 项、10 臂。同一研究可贡献多种环境。ΔZ 定义为 Het-EB 减 Global，负值表示前 50 个基因的实测平均 Z 更低。对照相同数据版本的固定 EB，CTL 和体内 WT 环境保留了至少 70% 的原有优势。CAR-T、IFN-γ、NK 与全局均值的差距均超过 0.10。CAI 在附件未给定合成公式，本次定义为环境内平均 ρ 减目标环境与其余环境的 ρ；极端 200 基因按两分数绝对值的最大值取前 200。只有一个同环境训练臂时，环境内 ρ 和 CAI 缺失。

{table(context.reset_index(),['context','Fixed_EB','Global_Immune_Avg','Het_EB','Het−Global','extreme_rho','within_rho','cai'],['环境','固定 EB','Global','Het-EB','ΔZ','极端基因 ρ','环境内 ρ','CAI'])}

CAI 与 ΔZ 在 35 个可估测试臂上的 Spearman ρ=−0.456，名义 p=0.0059；按研究聚合后 ρ=−0.386，p=0.114；按可估环境聚合只有 4 点，ρ=−0.400，p=0.600。CTL 的极端基因相关高于 NK，与预期排序有出入。[相关检验](../results/tables/december_audit/m2_alignment.csv)

**研究级配对与留出敏感性。** 每项研究内先平均逐臂差值，再作双侧 Wilcoxon 和 10,000 次整研究符号翻转。下表中反向率差用比例表示。扩充后 Het-EB 对全局均值的逐臂 ΔZ 为 −0.229，研究等权为 +0.024；放松同细胞系清零后研究均值变为负，二者均不显著。对 RRA 的反向率降低方向稳定；扩充后兼容主口径的双侧 p 未达到预设 0.02，统一清理旧筛选后达到。[完整端点对照](../results/tables/december_audit/m2_paired.csv)

{table(pd.concat(px),['数据','fold','metric','comp','n','arm_delta','study_delta','wilcoxon','flip_p'],['版本','留出','终点','对照','研究数','逐臂差','研究差','Wilcoxon p','翻转 p'],4)}

**混合效应与功效。** 以研究和环境作为交叉随机截距，以逐臂差值作为因变量，REML 拟合，全局截距采用 Satterthwaite 近似自由度；均值 Z 模型由 statsmodels 单独复核了截距和三个方差分量。边界方差按零处理，小样本区间为近似值。[LMM 结果](../results/tables/december_audit/m2_lmm.csv) · [独立数值核验](../results/tables/december_audit/m2_statsmodels_check.csv)

{table(lmm,['metric','beta','lo','hi','df','p','study_var','context_var','error_var'],['终点','截距','95%下限','95%上限','自由度','p','研究方差','环境方差','残差方差'],4)}

每格独立模拟 2,000 次；5 类随机环境，每类 K 项独立研究、每研究假设 2 臂。按拟合方差产生环境、研究与臂噪声，以 5 个环境均值作双尾 t 检验（平衡正态设计，自由度 4）。增加每类研究数只降低研究和残差贡献，环境间方差仍保留。三个效应在已模拟网格内均未达到 80%，不能据此外推一个具体最小数。下表为功效比例，图中带状区为蒙特卡洛二项 95% 区间。[逐格模拟](../results/tables/december_audit/m2_power.csv)

{md(read('m2_power').pivot(index='total',columns='effect',values='power').rename_axis('总研究数').reset_index())}

![5 类随机环境中，不同研究规模与目标效应的检验功效](../results/tables/december_audit/power.png)""",
    )
    ctab = read("m4_cohorts")
    scl = read("m4_sc_correlations")
    section(
        "恶性细胞 MHC-I、NK/CD8 与临床结局（实验 4.1–4.2）",
        f"""单细胞 GSE115978 有 {len(sc)} 例，17 例至少含 15 个恶性细胞。以恶性细胞 B2M、HLA-A/B/C 归一化表达均值为 MHC-I，免疫细胞分母仅含有明确注释的淋巴、髓系细胞。MHC-I 与 NK 占比的 Spearman ρ={scl.iloc[0].rho:.3f}（n=17，p={scl.iloc[0].p:.3f}）；与 NK/CD8 比的 ρ={scl.iloc[1].rho:.3f}（n=16，p={scl.iloc[1].p:.3f}），1 例无 CD8 分母。以低 MHC-I 下三分位、高 NK/CD8 上三分位且 NK>0 定义描述性亚群，2/16 可评估患者符合（占全部 17 例的 11.8%），Mel81 和 Mel112 均未治疗，每例仅捕获 2 个 NK 细胞。这一小组的治疗状态和细胞数不足以支持治疗获益结论。[逐患者单细胞计数](../results/tables/december_audit/m4_sc.csv)

临床分析纳入基线单药 ICB，每患者一条记录。Gide 的 73 份 PRE 里有 32 份联合治疗，单药 41 份按原表患者编号补回应答、死亡和随访时间。Riaz 以作者 S2 的周数转成天。Hugo 排除 Pt16.OnTx，并在患者层合并 Pt27A/B 两份基线活检；Braun 排除依维莫司。按 CR/PR 认定客观应答，SD/PD 为非应答，其余未明确应答者不计入此终点。[Gide 单药原表](https://ars.els-cdn.com/content/image/1-s2.0-S1535610819300376-mmc2.xlsx) · [Riaz 临床原表](https://ars.els-cdn.com/content/image/1-s2.0-S0092867417311224-mmc2.xlsx)

队列内先按基因标准化，以方案指定的 8 个 NK 标记和 5 个 CD8 标记按可用交集取均值并标准化。暴露为 NK z 分数减 CD8 z 分数。MHC-I 对 PTPRC 和 CD8 回归后取标准化残差。六队列的新旧相关都降低，但新签名最大相关仍为 {ctab.new_corr.max():.3f}。残差与 CD45 的 Pearson 绝对相关均小于 10⁻¹⁴，这是同一队列内含截距回归的代数结果；该检查本身不能证明肿瘤来源或消除总免疫浸润影响。[签名覆盖](../results/tables/december_audit/m4_coverage.csv) · [共线性与分母](../results/tables/december_audit/m4_cohorts.csv)

{table(ctab,['cohort','baseline_patients','os','events','orr','responses','old_corr','new_corr','ratio_cd45'],['队列','基线患者','OS可用','死亡','应答可用','CR/PR','旧NK-CD8 相关','新NK-CD8 相关','比值与CD45相关'])}

**基因组主暴露。** 以四基因的截断/移码/关键剪接等破坏性突变或可测得的纯合缺失为 loss=1；LOH 或意义未明错义突变单独出现时不判定功能缺失。Liu 有突变和基因级拷贝数，Braun 和 Riaz 有患者级突变；IMvigor210 的 392 基因靶向检测表不含这四基因。其他缺测患者保持缺失。可配对的 Braun/Liu/Riaz 各 123/121/46 例，仅 1/2/0 例符合暴露定义。不同队列可观测的变异类型不同，单次 DNA 改变也不足以确定表面蛋白丢失。OS 主模型交互 HR=1.035（95% CI 0.060–17.721，p=0.981）；3 例基因组改变携带者中有 2 例死亡。应答 Logistic 发生近完全分离，交互 OR 无法稳定估计。

**六队列表达残差分析。** Cox 按队列分层，Logistic 含队列固定效应，连续模型均含残差、NK/CD8、CD8 和交互。三分位在各队列内部确定，分组模型估计经 CD8 调整的 NK/CD8 斜率。HR/OR 按 NK 与 CD8 标准分之差增加 1 个单位解释，交互项为每增加 1 SD 的 MHC-I 残差时该效应比的倍数变化。CD8 主效应指向较好 OS 与应答；交互项和低 MHC-I 组均未显示预设优势。[全部临床模型](../results/tables/december_audit/m4_models.csv)

{table(models.query("exposure=='resid'"),['model','group','term','n','events','estimate','lo','hi','p'],['终点','分层','项','患者','死亡或应答','HR 或 OR','95%下限','95%上限','双侧 p'],4)}

**药理三档。** 沿用项目既有 ChEMBL 已批准直接作用注释、共靶范围与 T 细胞风险规则，按新核心筛选重跑关联候选。主表按靶点列示。图 6D 按药物及安全档去重，二者分母不同。这是药理注释和风险分层，临床交互未验证相应联合治疗疗效。[靶点主表](../results/tables/module4/m4_master_4layer_drug_roadmap.csv) · [图 6D 底表](../results/tables/module4/m4_icb_refractory_targetable_population.csv)

{md(tier)}""",
    )
    section(
        "复现与核对",
        """工程位于 `D:\\context-targets`。从工程根目录使用项目 Python 运行以下命令；01b 使用本地归档的目录快照和已经下载的 MAGeCK 表，缺少时从作者公开端点获取。05b 和 06b 同时输出扩充前、扩充后结果，uniform-qc 单独输出统一门槛结果。新增研究、所有可估指标、模拟和未达标结果均可从链接的 CSV 核对。原始数据包和临床工作簿需位于项目既有 data_raw 目录。

```powershell
python scripts/01b_icraft_audit.py
python scripts/02_clean_layer1_crispr.py
python scripts/05_module1_context_atlas.py
python scripts/05b_module1_flip_null_audit.py
python scripts/05b_module1_flip_null_audit.py --uniform-qc
python scripts/06_module2_switches_and_benchmark.py
python scripts/06b_module2_heterogeneity_eb_and_power.py
python scripts/06b_module2_heterogeneity_eb_and_power.py --uniform-qc
python scripts/07_module3_sc_patient_matching.py
python scripts/08_module4_clinical_icb_validation.py
python scripts/08b_module4_mhci_nk_interaction.py
python scripts/09_december_audit_report.py
```

随机种子为 20261201。测试折清零、药理分层、临床终点分母、置换 FDR、原始文件校验与 LMM 双实现的一致性由报告脚本核验。精确数字以链接的分析表为准。""",
    )
    if (REPORT.parent / "因果分析实验报告_2026-12-03.md").exists():
        chapters.insert(1, "2026-12-03 补充：随机对照预测性检验、同模型环境对比、DepMap 阴性对照校准及中介分析见[因果分析实验报告](因果分析实验报告_2026-12-03.md)。")
    REPORT.write_text("\n\n".join(chapters) + "\n", encoding="utf-8")
    for path, relative in [
        (ROOT / "README.md", "docs/" + REPORT.name),
        (ROOT / "docs/HANDOFF_2026-11-30.md", REPORT.name),
    ]:
        s = path.read_text(encoding="utf-8-sig")
        title, rest = s.split("\n", 1)
        mark = "<!-- december-audit-archive -->"
        if mark in rest:
            rest = rest.split(mark, 1)[1]
        rest = rest.strip()
        if path.name == "README.md":
            rest = (
                rest.replace("**主要发现**", "**2026-11-30 原版发现**")
                .replace(
                    "## 数据来源与研究设计", "## 2026-11-30 原版数据来源与研究设计"
                )
                .replace("## 主要结果", "## 2026-11-30 原版结果")
            )
        else:
            rest = rest.replace("## 一、全链路权威口径", "## 一、2026-11-30 历史口径")
        path.write_text(
            title
            + "\n\n## 2026-12-01 扩充与预设检验\n\n"
            + summary
            + f" [本轮完整结果与底表]({relative})\n\n## 2026-11-30 版本记录\n\n以下正文保留扩充前的研究设计和历史数字。项目图表目录已按扩充数据重新生成，本轮比较使用上方报告链接的表和图。\n\n"
            + mark
            + "\n\n"
            + rest
            + "\n",
            encoding="utf-8",
        )


if __name__ == "__main__":
    main()
