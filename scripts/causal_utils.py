"""causal_utils.py — 因果分析通用工具（只依赖 numpy / pandas / scikit-learn）。

放到 scripts/ 目录下，被 10_–14_ 号脚本 import。
所有函数都用固定随机种子，默认 20261201，与项目其余脚本一致。
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.base import clone
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.model_selection import KFold

SEED = 20261201
_trapz = getattr(np, "trapezoid", None) or np.trapz  # numpy<2 兼容


# ----------------------------------------------------------------------------
# 1. 生存结局 → RMST 伪观测值（pseudo-observations）
# ----------------------------------------------------------------------------
def km_rmst(time, event, horizon):
    """Kaplan–Meier 曲线下 0..horizon 的面积，即 RMST。time 与 horizon 同单位。"""
    time = np.asarray(time, float)
    event = np.asarray(event, int)
    ts = np.unique(time[(event == 1) & (time <= horizon)])
    survival, previous, area = 1.0, 0.0, 0.0
    for t in ts:
        area += survival * (t - previous)
        at_risk = np.sum(time >= t)
        deaths = np.sum((time == t) & (event == 1))
        survival *= 1.0 - deaths / at_risk
        previous = t
    return area + survival * (horizon - previous)


def rmst_pseudo(time, event, horizon, group=None):
    """Andersen 留一法伪观测值：theta_i = n*theta - (n-1)*theta_(-i)。

    group 不为空时在各组内分别计算（允许删失分布随治疗臂不同）。
    伪观测值的期望约等于 E[min(T, horizon) | X]（假设删失与 X 无关），
    因此可以把它当作连续结局喂给任何 CATE 学习器（含 CausalPFN）。
    """
    time = np.asarray(time, float)
    event = np.asarray(event, int)
    out = np.full(len(time), np.nan)
    groups = np.zeros(len(time)) if group is None else np.asarray(group)
    for g in np.unique(groups):
        idx = np.where(groups == g)[0]
        t, e = time[idx], event[idx]
        n = len(idx)
        full = km_rmst(t, e, horizon)
        ts = np.unique(t[(e == 1) & (t <= horizon)])
        risk = t[:, None] >= ts
        died = (t[:, None] == ts) & (e[:, None] == 1)
        at_risk = risk.sum(0) - risk.astype(int)
        deaths = died.sum(0) - died.astype(int)
        factors = 1 - np.divide(
            deaths, at_risk, out=np.zeros_like(at_risk, dtype=float), where=at_risk > 0
        )
        widths = np.diff(np.r_[0.0, ts, horizon])
        loo = widths[0] + np.cumprod(factors, axis=1) @ widths[1:]
        out[idx] = n * full - (n - 1) * loo
    return out


# ----------------------------------------------------------------------------
# 2. 带稳健标准误的 OLS（HC1），不依赖 statsmodels，便于在任何环境复核
# ----------------------------------------------------------------------------
def ols_hc1(y, X, names=None):
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    resid = y - X @ beta
    meat = (X * resid[:, None] ** 2).T @ X
    cov = XtX_inv @ meat @ XtX_inv * n / max(n - k, 1)
    se = np.sqrt(np.diag(cov))
    z = beta / se
    p = 2 * stats.t.sf(np.abs(z), df=max(n - k, 1))
    names = names or [f"x{i}" for i in range(k)]
    return pd.DataFrame({"term": names, "estimate": beta, "se": se, "t": z, "p": p})


# ----------------------------------------------------------------------------
# 3. 双稳健（AIPW）分数：随机对照中倾向得分 e 已知
# ----------------------------------------------------------------------------
def aipw_scores(y, w, X, e, learner=None, n_folds=5, seed=SEED):
    """交叉拟合的 AIPW 分数 Gamma_i，满足 E[Gamma_i | X_i] = tau(X_i)。

    e 可以是常数（RCT 的随机化比例）或长度为 n 的数组（观察性研究里估计的倾向得分）。
    """
    y = np.asarray(y, float)
    w = np.asarray(w, int)
    X = np.asarray(X, float)
    e = np.broadcast_to(np.asarray(e, float), y.shape)
    learner = learner or GradientBoostingRegressor(
        n_estimators=200,
        max_depth=2,
        learning_rate=0.05,
        subsample=0.8,
        random_state=seed,
    )
    mu0 = np.zeros_like(y)
    mu1 = np.zeros_like(y)
    for tr, te in KFold(n_folds, shuffle=True, random_state=seed).split(X):
        for arm, mu in ((0, mu0), (1, mu1)):
            m = clone(learner).fit(X[tr][w[tr] == arm], y[tr][w[tr] == arm])
            mu[te] = m.predict(X[te])
    gamma = mu1 - mu0 + w * (y - mu1) / e - (1 - w) * (y - mu0) / (1 - e)
    return gamma


def blp_test(gamma, tau_hat):
    """Chernozhukov 等的 Best Linear Predictor 检验。

    回归 Gamma ~ 1 + (tau_hat - mean)。截距≈ATE；斜率 >0 且显著 → 模型抓到了真实异质性；
    斜率≈1 → 校准良好。tau_hat 必须是“没见过这批样本”的预测（交叉拟合或独立折）。
    """
    tau_c = np.asarray(tau_hat, float) - np.mean(tau_hat)
    X = np.column_stack([np.ones_like(tau_c), tau_c])
    res = ols_hc1(gamma, X, ["ATE", "het_slope"])
    # 斜率的单侧检验：H0 slope<=0
    res.loc[1, "p_one_sided"] = stats.norm.sf(res.loc[1, "t"])
    return res


def toc_autoc(gamma, priority, n_boot=1000, seed=SEED, grid=None):
    """Targeting Operator Characteristic 曲线与 AUTOC（Yadlowsky 等 RATE 框架的简化版）。

    TOC(q) = 优先级最高的 q 比例患者的平均 Gamma - 全体平均 Gamma。
    AUTOC 显著 >0 → 按 priority 排序确实能找出获益更大的人。
    """
    gamma = np.asarray(gamma, float)
    priority = np.asarray(priority, float)
    grid = np.linspace(0.05, 1.0, 20) if grid is None else grid
    rng = np.random.default_rng(seed)

    def _curve(g, p):
        order = np.argsort(-p, kind="stable")
        gs = g[order]
        csum = np.cumsum(gs)
        n = len(g)
        toc = np.array(
            [
                csum[max(int(np.ceil(q * n)), 1) - 1] / max(int(np.ceil(q * n)), 1)
                for q in grid
            ]
        )
        return toc - g.mean()

    toc = _curve(gamma, priority)
    autoc = _trapz(toc, grid) / (grid[-1] - grid[0])
    boots = []
    n = len(gamma)
    for _ in range(n_boot):
        b = rng.integers(0, n, n)
        tb = _curve(gamma[b], priority[b])
        boots.append(_trapz(tb, grid) / (grid[-1] - grid[0]))
    se = np.std(boots, ddof=1)
    return {
        "grid": grid,
        "toc": toc,
        "autoc": autoc,
        "se": se,
        "p_one_sided": stats.norm.sf(autoc / se),
    }


# ----------------------------------------------------------------------------
# 4. 两个基础 CATE 学习器（不依赖 econml），用于半合成基准和兜底
# ----------------------------------------------------------------------------
def t_learner(X_tr, w_tr, y_tr, X_ev, learner=None, seed=SEED):
    learner = learner or GradientBoostingRegressor(
        n_estimators=200, max_depth=2, learning_rate=0.05, random_state=seed
    )
    m1 = clone(learner).fit(X_tr[w_tr == 1], y_tr[w_tr == 1])
    m0 = clone(learner).fit(X_tr[w_tr == 0], y_tr[w_tr == 0])
    return m1.predict(X_ev) - m0.predict(X_ev)


def dr_learner(X_tr, w_tr, y_tr, X_ev, e, learner=None, final=None, seed=SEED):
    """Kennedy DR-learner：先算交叉拟合 AIPW 分数，再把分数对 X 回归。"""
    gamma = aipw_scores(y_tr, w_tr, X_tr, e, learner=learner, seed=seed)
    final = final or GradientBoostingRegressor(
        n_estimators=150, max_depth=2, learning_rate=0.05, random_state=seed
    )
    return clone(final).fit(X_tr, gamma).predict(X_ev)


def linear_interaction(X_tr, w_tr, y_tr, X_ev):
    """预设的线性交互模型：y ~ X + w + w*X，CATE = b_w + b_wx' x。"""
    Z = np.column_stack([np.ones(len(y_tr)), X_tr, w_tr, w_tr[:, None] * X_tr])
    beta = np.linalg.lstsq(Z, y_tr, rcond=None)[0]
    p = X_tr.shape[1]
    b_w, b_wx = beta[1 + p], beta[2 + p :]
    return b_w + X_ev @ b_wx


# ----------------------------------------------------------------------------
# 5. CRISPR 层：同一研究 × 同一细胞模型内部的环境对比 + 符号翻转零分布
# ----------------------------------------------------------------------------
def within_block_contrasts(long_df, ctx_a, ctx_b, block_cols=("study", "model")):
    """long_df 列：gene, study, model, context, z（每行一个筛选臂的基因 Z 值）。

    返回 genes × blocks 的矩阵 D，D[g,b] = 该 block 内 mean(z|ctx_a) - mean(z|ctx_b)。
    只有同时含 ctx_a 与 ctx_b 的 block 才进入（这是“同研究同模型配对”的设计）。
    """
    df = long_df[long_df["context"].isin([ctx_a, ctx_b])].copy()
    df["block"] = df[list(block_cols)].astype(str).agg("|".join, axis=1)
    has_both = df.groupby("block")["context"].nunique()
    keep = has_both[has_both == 2].index
    df = df[df["block"].isin(keep)]
    m = df.groupby(["gene", "block", "context"])["z"].mean().unstack("context")
    d = (m[ctx_a] - m[ctx_b]).unstack("block")
    za = m[ctx_a].unstack("block")
    zb = m[ctx_b].unstack("block")
    return d, za, zb


def moderated_mean_test(D, prior_df=4.0):
    """对每个基因的 block 对比做 limma 风格的方差收缩 t 检验（block 数通常只有 2–8）。"""
    n_b = D.notna().sum(axis=1)
    mean = D.mean(axis=1)
    var = D.var(axis=1, ddof=1)
    s0 = np.nanmedian(var[n_b >= 2])
    df_g = (n_b - 1).clip(lower=0)
    var_mod = (prior_df * s0 + df_g * var.fillna(0)) / (prior_df + df_g)
    se = np.sqrt(var_mod / n_b.replace(0, np.nan))
    t = mean / se
    p = 2 * stats.t.sf(np.abs(t), df=prior_df + df_g)
    return pd.DataFrame(
        {"n_blocks": n_b, "mean_contrast": mean, "se": se, "t": t, "p": p}
    )


def sign_flip_null(D, stat_fn, n_perm=2000, seed=SEED):
    """设计层面的零分布：在原假设“环境对该 block 无作用”下，每个 block 的对比符号可交换。

    同一次置换对所有基因用同一个符号向量（保留基因间相关），返回 stat_fn(D_flipped) 的分布。
    block 数为 B 时最多 2^B 种不同翻转；B 很小时请直接枚举并如实报告最小可达 p 值。
    """
    rng = np.random.default_rng(seed)
    B = D.shape[1]
    out = []
    for _ in range(n_perm):
        s = rng.choice([-1.0, 1.0], size=B)
        out.append(stat_fn(D * s))
    return np.array(out)


# ----------------------------------------------------------------------------
# 6. 回归法中介分析（VanderWeele，含暴露×中介交互，连续 M 与连续 Y）
# ----------------------------------------------------------------------------
def mediation_vdw(df, a, m, y, covars, a1=1.0, a0=0.0, n_boot=2000, seed=SEED):
    """返回 NDE / NIE / TE 及 bootstrap 95% 区间。协变量取均值处（c = mean(C)）。

    y 可以是 RMST 伪观测值（月），这样 NDE/NIE 的单位就是“多活/少活的月数”。
    """
    rng = np.random.default_rng(seed)

    def _est(d):
        C = d[covars].to_numpy(float) if covars else np.zeros((len(d), 0))
        A = d[a].to_numpy(float)
        M = d[m].to_numpy(float)
        Y = d[y].to_numpy(float)
        Xm = np.column_stack([np.ones(len(d)), A, C])
        bm = np.linalg.lstsq(Xm, M, rcond=None)[0]
        Xy = np.column_stack([np.ones(len(d)), A, M, A * M, C])
        by = np.linalg.lstsq(Xy, Y, rcond=None)[0]
        b0, b1, b2 = bm[0], bm[1], bm[2:]
        t1, t2, t3 = by[1], by[2], by[3]
        cbar = C.mean(axis=0) if C.shape[1] else np.zeros(0)
        nde = (t1 + t3 * (b0 + b1 * a0 + b2 @ cbar)) * (a1 - a0)
        nie = (t2 * b1 + t3 * b1 * a1) * (a1 - a0)
        return nde, nie, nde + nie

    point = _est(df)
    if n_boot > 0:
        boots = np.array(
            [_est(df.iloc[rng.integers(0, len(df), len(df))]) for _ in range(n_boot)]
        )
        lo, hi = np.percentile(boots, [2.5, 97.5], axis=0)
    else:
        lo = hi = np.full(3, np.nan)
    res = pd.DataFrame(
        {"effect": ["NDE", "NIE", "TE"], "estimate": point, "ci_low": lo, "ci_high": hi}
    )
    res["prop_mediated"] = [
        np.nan,
        point[1] / point[2] if point[2] != 0 else np.nan,
        np.nan,
    ]
    return res


# ----------------------------------------------------------------------------
# 7. 部分线性模型的双重/去偏机器学习（DML-PLR，partialling-out），不依赖 doubleml
# ----------------------------------------------------------------------------
def dml_plr(
    y, d, X, learner_y=None, learner_d=None, n_folds=5, n_rep=5, seed=SEED, groups=None
):
    """估计 y = theta*d + g(X) + e 中的 theta（d 可为 0/1 或连续）。

    交叉拟合残差化：y~ = y - E[y|X]，d~ = d - E[d|X]，theta = sum(d~ y~)/sum(d~^2)。
    多次重复取中位数（Chernozhukov 2018 推荐），标准误按影响函数计算。
    groups 不为空时按组切分折（例如同一患者来源的细胞系放同一折）。
    """
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.model_selection import GroupKFold

    y = np.asarray(y, float)
    d = np.asarray(d, float)
    X = np.asarray(X, float)
    learner_y = learner_y or RandomForestRegressor(
        n_estimators=300,
        min_samples_leaf=5,
        max_features=0.5,
        n_jobs=-1,
        random_state=seed,
    )
    learner_d = learner_d or RandomForestRegressor(
        n_estimators=300,
        min_samples_leaf=5,
        max_features=0.5,
        n_jobs=-1,
        random_state=seed,
    )
    thetas, ses = [], []
    for r in range(n_rep):
        ry = np.zeros_like(y)
        rd = np.zeros_like(d)
        if groups is None:
            splits = KFold(n_folds, shuffle=True, random_state=seed + r).split(X)
        else:
            ug = np.unique(groups)
            perm = np.random.default_rng(seed + r).permutation(len(ug))
            gmap = dict(zip(ug, perm))
            splits = GroupKFold(n_folds).split(X, groups=np.vectorize(gmap.get)(groups))
        for tr, te in splits:
            ry[te] = y[te] - clone(learner_y).fit(X[tr], y[tr]).predict(X[te])
            rd[te] = d[te] - clone(learner_d).fit(X[tr], d[tr]).predict(X[te])
        theta = np.sum(rd * ry) / np.sum(rd**2)
        psi = (ry - theta * rd) * rd
        J = np.mean(rd**2)
        se = np.sqrt(np.mean(psi**2) / J**2 / len(y))
        thetas.append(theta)
        ses.append(se)
    thetas, ses = np.array(thetas), np.array(ses)
    th = np.median(thetas)
    se = np.sqrt(np.median(ses**2 + (thetas - th) ** 2))
    t = th / se
    return {
        "theta": th,
        "se": se,
        "t": t,
        "p": 2 * stats.norm.sf(abs(t)),
        "theta_reps": thetas,
    }


def empirical_calibration(t_negative_controls, t_observed):
    """用阴性对照的 t 统计量拟合经验零分布 N(mu, sigma)，返回校准后的 z 与双侧 p。

    思路来自药物流行病学的 empirical calibration：如果阴性对照的 t 不以 0 为中心或方差 >1，
    说明还有系统性偏倚（残余混杂、批次、测量），观察到的 t 需要按同样的偏倚“折算”。
    """
    nc = np.asarray(t_negative_controls, float)
    nc = nc[np.isfinite(nc)]
    mu, sd = np.median(nc), 1.4826 * np.median(np.abs(nc - np.median(nc)))
    z = (np.asarray(t_observed, float) - mu) / sd
    return {
        "null_mu": mu,
        "null_sd": sd,
        "z_cal": z,
        "p_cal": 2 * stats.norm.sf(np.abs(z)),
    }


def dml_plr_matrix(Y, D, X, learner=None, n_folds=5, n_rep=3, seed=SEED):
    """批量 DML-PLR：Y 为 n×G（多个基因的 Chronos），D 为 n×K（多个开关特征）。

    关键技巧：在同一套交叉拟合折上，y 的残差只依赖基因、d 的残差只依赖特征，
    所以各算一次，所有 (特征, 基因) 配对的 theta 都能用矩阵乘法一次得到。
    返回 theta / se 两个 K×G 数组（多次重复取中位数）。
    """
    from sklearn.ensemble import HistGradientBoostingRegressor

    Y = np.asarray(Y, float)
    D = np.asarray(D, float)
    X = np.asarray(X, float)
    learner = learner or HistGradientBoostingRegressor(
        max_iter=80,
        learning_rate=0.05,
        max_leaf_nodes=15,
        min_samples_leaf=20,
        random_state=seed,
    )
    n = len(X)
    th_all, se_all = [], []
    for r in range(n_rep):
        RY = np.zeros_like(Y)
        RD = np.zeros_like(D)
        for tr, te in KFold(n_folds, shuffle=True, random_state=seed + r).split(X):
            from joblib import Parallel, delayed

            def residual(col):
                return col[te] - clone(learner).fit(X[tr], col[tr]).predict(X[te])

            responses = np.column_stack((Y, D))
            result = np.column_stack(
                Parallel(n_jobs=4, prefer="threads")(
                    delayed(residual)(col) for col in responses.T
                )
            )
            RY[te], RD[te] = result[:, : Y.shape[1]], result[:, Y.shape[1] :]
        J = (RD**2).mean(axis=0)  # K
        theta = (RD.T @ RY) / n / J[:, None]  # K×G
        # psi_i = (ry - theta*rd)*rd → E[psi^2] = E[rd^2 ry^2] - 2θE[rd^3 ry] + θ^2 E[rd^4]
        m22 = (RD**2).T @ (RY**2) / n
        m31 = (RD**3).T @ RY / n
        m4 = (RD**4).mean(axis=0)[:, None]
        var_psi = m22 - 2 * theta * m31 + theta**2 * m4
        se = np.sqrt(var_psi / J[:, None] ** 2 / n)
        th_all.append(theta)
        se_all.append(se)
    th_all, se_all = np.stack(th_all), np.stack(se_all)
    th = np.median(th_all, axis=0)
    se = np.sqrt(np.median(se_all**2 + (th_all - th) ** 2, axis=0))
    return th, se
