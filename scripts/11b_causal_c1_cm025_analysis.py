r"""实验 C1 第 2–6 步：在 CheckMate 025 随机对照中区分“预后”与“预测”生物标志物。

运行前提：已完成实验 C0，并把 docs/C1_预注册分析计划.md 定稿（主假设、时间窗 HORIZON、协变量）。
运行：python scripts/11b_causal_c1_cm025_analysis.py            # 主分析
      python scripts/11b_causal_c1_cm025_analysis.py --pfn      # 追加 CausalPFN 敏感性分析
输出：results/tables/causal/c1_*.csv，以及供 R/grf 使用的 c1_cm025_for_grf.csv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from causal_utils import SEED, blp_test, km_rmst, ols_hc1, rmst_pseudo, toc_autoc

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results/tables/causal"

# ======== 以下内容必须与预注册文件一致，改动需在文件里留痕 ========
HORIZON = 24.0  # RMST 截断时间（月）
PRIMARY = ["cd8"]  # H1：CD8 浸润是否修饰 nivolumab 相对 everolimus 的获益
SECONDARY = ["ctl_ifn", "nk", "mhc_resid", "emt", "del9p21", "pbrm1_lof"]  # Holm 校正
COVARS = ["age_z", "male", "prior_tx", "sample_met"]  # 预后调整，提高精度
STRATA = "mskcc_int"  # CM-025 的随机化分层因素之一
CATE_X = ["cd8", "nk", "mhc_resid", "ctl_ifn", "emt", "age_z", "mskcc_int", "prior_tx"]
# ==================================================================


def holm(p):
    p = np.asarray(p, float)
    m = len(p)
    adj = np.empty(m)
    running = 0.0
    for rank, i in enumerate(np.argsort(p)):
        running = max(running, (m - rank) * p[i])
        adj[i] = min(1.0, running)
    return adj


def smd(x, w):
    a, b = x[w == 1], x[w == 0]
    return (a.mean() - b.mean()) / np.sqrt((a.var() + b.var()) / 2)


def step1_balance(d):
    rows = []
    for c in [c for c in COVARS + [STRATA] + PRIMARY + SECONDARY if c in d.columns]:
        x = d[c].astype(float)
        ok = x.notna()
        rows.append(
            dict(
                variable=c,
                n=int(ok.sum()),
                mean_nivo=x[ok & (d.nivo == 1)].mean(),
                mean_evero=x[ok & (d.nivo == 0)].mean(),
                smd=smd(x[ok], d.nivo[ok]),
            )
        )
    bal = pd.DataFrame(rows)
    bal.to_csv(OUT / "c1_step1_balance.csv", index=False, encoding="utf-8-sig")
    print(
        "[1] 随机化平衡（|SMD|>0.1 需在报告中说明并做调整敏感性）\n",
        bal.round(3).to_string(index=False),
    )


def km_median(t, e):
    order = np.argsort(t)
    t, e = t[order], e[order]
    s = 1.0
    for ti in np.unique(t[e == 1]):
        s *= 1 - ((t == ti) & (e == 1)).sum() / (t >= ti).sum()
        if s <= 0.5:
            return ti
    return np.nan


def step2_sanity(d):
    print("\n[2] 结局编码与整体疗效核对")
    for arm, g in d.groupby("nivo"):
        print(
            f"  {'nivolumab ' if arm else 'everolimus'}: n={len(g)}, 死亡={int(g.os_event.sum())}, "
            f"KM 中位 OS={km_median(g.os_m.to_numpy(), g.os_event.to_numpy().astype(int)):.1f} 月, "
            f"RMST({HORIZON:.0f}m)={km_rmst(g.os_m, g.os_event, HORIZON):.2f} 月"
        )
    print(
        "  对照：CheckMate 025 全试验中位 OS 为 25.0 vs 19.6 月（HR 0.73）。若 RNA 子集方向相反，"
        "先检查 OS_CNSR 编码。"
    )
    at_risk = {
        ("nivolumab" if k else "everolimus"): round(
            float((g.os_m >= HORIZON).mean()), 2
        )
        for k, g in d.groupby("nivo")
    }
    print(
        f"  {HORIZON:.0f} 个月时仍在随访中的比例：{at_risk}（任一臂 <10% 时应缩短 HORIZON）"
    )


def cox_interaction(d, bm, covariates=None, stratify=True, endpoint="os", ph=False):
    from lifelines import CoxPHFitter

    covariates = COVARS if covariates is None else covariates
    cols = [endpoint + "_m", endpoint + "_event", "nivo", bm] + [
        c for c in covariates if c in d.columns
    ]
    dd = (
        d[cols + ([STRATA] if stratify and STRATA in d.columns else [])].dropna().copy()
    )
    dd["nivo_x_bm"] = dd["nivo"] * dd[bm]
    cph = CoxPHFitter(penalizer=0.0)
    cph.fit(
        dd,
        duration_col=endpoint + "_m",
        event_col=endpoint + "_event",
        strata=[STRATA] if STRATA in dd.columns else None,
        fit_options={"precision": 1e-11},
    )
    if ph:
        from lifelines.statistics import proportional_hazard_test

        ph_test = proportional_hazard_test(cph, dd, time_transform="rank").summary
        ph_test.to_csv(OUT / "c1_ph_test.csv")
    s = cph.summary
    # 臂内“预后”斜率：everolimus 臂即 bm 系数；nivolumab 臂 = bm + 交互
    V = cph.variance_matrix_
    b_niv = s.loc[bm, "coef"] + s.loc["nivo_x_bm", "coef"]
    se_niv = np.sqrt(
        V.loc[bm, bm] + V.loc["nivo_x_bm", "nivo_x_bm"] + 2 * V.loc[bm, "nivo_x_bm"]
    )
    return dict(
        biomarker=bm,
        n=len(dd),
        events=int(dd[endpoint + "_event"].sum()),
        hr_interaction=np.exp(s.loc["nivo_x_bm", "coef"]),
        ci_low=s.loc["nivo_x_bm", "exp(coef) lower 95%"],
        ci_high=s.loc["nivo_x_bm", "exp(coef) upper 95%"],
        p_interaction=s.loc["nivo_x_bm", "p"],
        hr_bm_in_everolimus=np.exp(s.loc[bm, "coef"]),
        p_bm_in_everolimus=s.loc[bm, "p"],
        hr_bm_in_nivolumab=np.exp(b_niv),
        p_bm_in_nivolumab=2 * stats.norm.sf(abs(b_niv / se_niv)),
        hr_nivo_at_bm0=np.exp(s.loc["nivo", "coef"]),
    )


def step3_cox(d):
    print(
        "\n[3] 预设交互（Cox，按 MSKCC 分层）：HR_interaction <1 表示标志物越高、nivolumab 相对获益越大"
    )
    try:
        import lifelines  # noqa: F401
    except ImportError:
        print("  未安装 lifelines，跳过 Cox（pip install lifelines）")
        return None
    rows = [
        cox_interaction(d, bm, ph=True) | {"tier": "primary"}
        for bm in PRIMARY
        if bm in d.columns
    ]
    rows += [
        cox_interaction(d, bm) | {"tier": "secondary"}
        for bm in SECONDARY
        if bm in d.columns
    ]
    res = pd.DataFrame(rows)
    sec = res.tier == "secondary"
    if sec.any():
        res.loc[sec, "p_holm"] = holm(res.loc[sec, "p_interaction"].to_numpy())
    res.to_csv(OUT / "c1_step3_cox_interactions.csv", index=False, encoding="utf-8-sig")
    print(res.round(4).to_string(index=False))
    return res


def step4_rmst(d):
    print(f"\n[4] 加性尺度：RMST({HORIZON:.0f}m) 伪观测值回归（单位：月）")
    d = d.copy()
    d["y_rmst"] = rmst_pseudo(d.os_m, d.os_event.astype(int), HORIZON, group=d.nivo)
    rows = []
    for bm in [b for b in PRIMARY + SECONDARY if b in d.columns]:
        dd = d.dropna(
            subset=[bm, STRATA] + [c for c in COVARS if c in d.columns]
        ).copy()
        cov = [c for c in COVARS if c in dd.columns]
        risk = pd.get_dummies(
            dd[STRATA].astype(str), prefix="risk", drop_first=True, dtype=float
        )
        dd["y_rmst"] = rmst_pseudo(dd.os_m, dd.os_event, HORIZON, group=dd.nivo)
        X = np.column_stack(
            [np.ones(len(dd)), dd.nivo, dd[bm], dd.nivo * dd[bm], dd[cov], risk]
        )
        r = ols_hc1(
            dd.y_rmst, X, ["const", "nivo", bm, "nivo_x_bm"] + cov + list(risk.columns)
        ).set_index("term")
        # 三分位（二值标志物直接按 0/1）各组内的 RMST 差
        grp = (
            dd[bm]
            if dd[bm].nunique() <= 2
            else pd.qcut(dd[bm], 3, labels=["T1_low", "T2", "T3_high"])
        )
        sub = {
            (f"{float(k):g}" if not isinstance(k, str) else k): (
                g.loc[g.nivo == 1, "y_rmst"].mean()
                - g.loc[g.nivo == 0, "y_rmst"].mean()
            )
            for k, g in dd.groupby(grp, observed=True)
        }
        rows.append(
            dict(
                biomarker=bm,
                n=len(dd),
                ate_months_at_bm0=r.loc["nivo", "estimate"],
                interaction_months_per_unit=r.loc["nivo_x_bm", "estimate"],
                se=r.loc["nivo_x_bm", "se"],
                p=r.loc["nivo_x_bm", "p"],
                **{f"rmst_diff_{k}": v for k, v in sub.items()},
            )
        )
    res = pd.DataFrame(rows)
    sec = res.biomarker.isin(SECONDARY)
    res.loc[sec, "p_holm"] = holm(res.loc[sec, "p"])
    res["ci_low"] = res.interaction_months_per_unit - 1.96 * res.se
    res["ci_high"] = res.interaction_months_per_unit + 1.96 * res.se
    res.to_csv(
        OUT / "c1_step4_rmst_interactions.csv", index=False, encoding="utf-8-sig"
    )
    print(res.round(3).to_string(index=False))
    return d


def step5_threeway(d):
    """预设机制假设 MHC-I 残差 ×(NK−CD8) × 治疗臂：功效很低，只报效应量与区间，不下结论。"""
    try:
        from lifelines import CoxPHFitter
    except ImportError:
        return
    cov = [c for c in COVARS if c in d.columns]
    dd = (
        d[["os_m", "os_event", "nivo", "mhc_resid", "ratio", "cd8"] + cov + [STRATA]]
        .dropna()
        .copy()
    )
    for a, b in [
        ("nivo", "mhc_resid"),
        ("nivo", "ratio"),
        ("mhc_resid", "ratio"),
        ("nivo", "cd8"),
    ]:
        dd[f"{a}_x_{b}"] = dd[a] * dd[b]
    dd["nivo_x_mhc_x_ratio"] = dd.nivo * dd.mhc_resid * dd.ratio
    cph = CoxPHFitter().fit(dd, "os_m", "os_event", strata=[STRATA])
    r = cph.summary.loc[
        ["nivo_x_mhc_x_ratio"],
        ["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"],
    ]
    r.to_csv(OUT / "c1_step5_threeway_exploratory.csv", encoding="utf-8-sig")
    print("\n[5] 三阶交互（探索性）\n", r.round(4).to_string())


def step6_export(d):
    cols = ["patient_id", "nivo", "os_m", "os_event", "y_rmst"] + [
        c for c in CATE_X if c in d.columns
    ]
    d[cols].dropna().to_csv(
        OUT / "c1_cm025_for_grf.csv", index=False, encoding="utf-8-sig"
    )
    print(
        "\n[6] 已导出 c1_cm025_for_grf.csv，接着运行：Rscript scripts/11c_causal_c1_csf.R"
    )


def step7_pfn(d, reps=10):
    """CausalPFN 作为敏感性估计器：与预设线性交互模型在同一套交叉拟合折上比较 BLP 与 AUTOC。"""
    from causal_learners import crossfit

    dd = d.dropna(subset=CATE_X)
    x = dd[CATE_X].to_numpy(float)
    x = (x - x.mean(0)) / x.std(0)
    rows = []
    for rep in range(reps):
        preds, gamma, halves = crossfit(
            x,
            dd.nivo.to_numpy(int),
            dd.os_m.to_numpy(),
            dd.os_event.to_numpy(),
            HORIZON,
            SEED + rep,
            ["causalpfn", "cd8_interaction", "linear_interaction"],
        )
        ev = halves[0]
        for method, pred in preds.items():
            b = blp_test(gamma[ev], pred[ev]).iloc[1]
            a = toc_autoc(gamma[ev], pred[ev], n_boot=1000, seed=SEED + rep)
            rows.append(
                dict(
                    rep=rep,
                    learner=method,
                    blp_slope=b.estimate,
                    blp_p=b.p_one_sided,
                    autoc=a["autoc"],
                    autoc_p=a["p_one_sided"],
                )
            )
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "c1_step7_causalpfn_vs_linear.csv", index=False)
    med = table.groupby("learner").median().drop(columns="rep")
    med["blp_p_aggregated"] = (2 * med.blp_p).clip(upper=1)
    med["autoc_p_aggregated"] = (2 * med.autoc_p).clip(upper=1)
    med.to_csv(OUT / "c1_step7_split_summary.csv")


def main(run_pfn):
    global HORIZON
    d = pd.read_csv(OUT / "c1_cm025_analysis_set.csv").merge(
        pd.read_csv(OUT / "c1_cm025_outcomes_LOCKED.csv"),
        on="patient_id",
        validate="one_to_one",
    )
    d = d.dropna(subset=["os_m", "os_event"])
    if STRATA in d.columns:
        d[STRATA] = d[STRATA].fillna(-1)
    print(f"分析集：{len(d)} 例")
    HORIZON = (
        18.0
        if (d.assign(at24=d.os_m >= 24).groupby("nivo").at24.mean() < 0.10).any()
        else 24.0
    )
    step1_balance(d)
    step2_sanity(d)
    step3_cox(d)
    d = step4_rmst(d)
    step5_threeway(d)
    step6_export(d)
    if run_pfn:
        step7_pfn(d)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pfn", action="store_true")
    main(ap.parse_args().pfn)
