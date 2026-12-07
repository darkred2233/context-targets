"""Design estimability and pooled REML for diagnostics 16 and 17."""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy import linalg, optimize

from immune_audit_common import legacy

SEED = 20261201
# 细胞模型 → 癌种（用于“癌种”层级；新增模型时在这里补）
CANCER_TYPE = {
    "4t1": "Breast", "emt6": "Breast", "mdamb231": "Breast",
    "a375": "Melanoma", "b16": "Melanoma", "d10": "Melanoma", "mel624": "Melanoma", "yummer": "Melanoma",
    "ct26": "Colorectal", "mc38": "Colorectal", "hct15": "Colorectal", "ht29": "Colorectal", "sw620": "Colorectal",
    "hupt3": "Pancreatic", "kp4": "Pancreatic", "kpc": "Pancreatic", "panc02": "Pancreatic",
    "llc": "Lung", "renca": "Kidney", "id8": "Ovarian",
    "k562": "Leukemia_CML", "nalm6": "Leukemia_BALL", "ball": "Leukemia_BALL",
    "u87": "Glioblastoma", "pbt030": "Glioblastoma", "pbt036": "Glioblastoma",
}


def build_arm_table(meta: pd.DataFrame, tiers=("CORE_GENOMEWIDE",), contexts=None) -> pd.DataFrame:
    """把筛选级元数据压成“环境 × 研究 × 模型”的臂（与 06b 的臂定义一致）。"""
    m = meta[meta["perturbation_side"].eq("Cancer_Cell") & meta["qc_tier"].isin(tiers)].copy()
    if contexts is not None:
        m = m[m["refined_context"].isin(contexts)]
    m["model_key"] = m["cell_line"].map(legacy.canonical_model_key)
    arms = (m.groupby(["refined_context", "study_id", "model_key"])
            .agg(n_screens=("screen_id", "size"), species=("species", "first"),
                 screen_ids=("screen_id", lambda s: "|".join(s)))
            .reset_index()
            .rename(columns={"refined_context": "context", "study_id": "study", "model_key": "model"}))
    arms["block"] = arms["study"] + "|" + arms["model"]
    arms["cancer"] = arms["model"].map(CANCER_TYPE).fillna("Unknown")
    arms["key"] = arms["context"] + "__" + arms["study"] + "__" + arms["model"]
    return arms


# ----------------------------------------------------------------------------
# 1. 可识别性：可估计函数检验
# ----------------------------------------------------------------------------
ADJUSTMENTS = {
    "M0_naive": [],                       # 不调整：总能算出差值，但与研究/模型混杂
    "M1_study_FE": ["study"],             # 调整研究批次
    "M2_study_model_FE": ["study", "model"],  # 研究与模型可加（假设无研究×模型交互）
    "M3_block_FE": ["block"],             # 研究×模型 block：只用同研究同模型内部的对比
}


def _design(arms: pd.DataFrame, contexts, terms):
    cols = [np.ones(len(arms))]
    names = ["intercept"]
    C = pd.get_dummies(arms["context"]).reindex(columns=contexts, fill_value=0).astype(float)
    cols.append(C.to_numpy())
    names += list(contexts)
    for t in terms:
        D = pd.get_dummies(arms[t]).astype(float)
        cols.append(D.to_numpy())
        names += [f"{t}:{c}" for c in D.columns]
    return np.column_stack(cols), names


def contrast_identifiability(arms: pd.DataFrame, contexts=None, adjustments=ADJUSTMENTS, tol=1e-8) -> pd.DataFrame:
    """对每一对环境 (a, b)，检验 beta_a - beta_b 在各调整模型下是否可估计，并给出精度。

    可估计 ⇔ L 位于设计矩阵行空间：||L - L X^+ X|| ≈ 0。
    var_factor = L (X'X)^+ L'，即对比方差 / 残差方差；n_eff_pairs = 2 / var_factor
    （相当于多少个“同 block 一对一”的配对）。
    """
    contexts = sorted(arms["context"].unique()) if contexts is None else list(contexts)
    blk = arms.groupby("block")["context"].agg(set)
    std = arms.groupby("study")["context"].agg(set)
    rows = []
    designs = {k: _design(arms, contexts, v) for k, v in adjustments.items()}
    proj = {k: np.linalg.pinv(X) @ X for k, (X, _) in designs.items()}
    xtx = {k: np.linalg.pinv(X.T @ X) for k, (X, _) in designs.items()}
    for a, b in itertools.combinations(contexts, 2):
        rec = dict(ctx_a=a, ctx_b=b,
                   n_arms_a=int((arms.context == a).sum()), n_arms_b=int((arms.context == b).sum()),
                   direct_blocks=int(sum(a in s and b in s for s in blk)),
                   direct_studies=int(sum(a in s and b in s for s in std)))
        for k, (X, names) in designs.items():
            L = np.zeros(X.shape[1])
            L[names.index(a)], L[names.index(b)] = 1.0, -1.0
            ok = np.linalg.norm(L - L @ proj[k]) < tol * max(1.0, np.linalg.norm(L))
            vf = float(L @ xtx[k] @ L) if ok else np.nan
            rec[f"{k}_estimable"] = bool(ok)
            rec[f"{k}_var_factor"] = vf
            rec[f"{k}_n_eff_pairs"] = 2.0 / vf if ok and vf > 0 else np.nan
        if rec["direct_blocks"] > 0:
            cls = "I_同研究同模型直接配对"
        elif rec["M3_block_FE_estimable"]:
            cls = "II_间接可识别(依赖传递性)"
        elif rec["M2_study_model_FE_estimable"]:
            cls = "III_仅在研究与模型可加假设下可识别"
        elif rec["M1_study_FE_estimable"]:
            cls = "III_仅在研究固定效应下可识别"
        else:
            cls = "IV_调整研究后不可估计"
        rec["identifiability_class"] = cls
        rows.append(rec)
    return pd.DataFrame(rows)


def context_collinearity(arms: pd.DataFrame) -> pd.DataFrame:
    """每个环境的指示变量能被研究（及研究+模型）哑变量解释多少：R²=1 表示与研究完全共线。"""
    S = pd.get_dummies(arms["study"]).astype(float).to_numpy()
    SM = np.column_stack([S, pd.get_dummies(arms["model"]).astype(float).to_numpy()])
    out = []
    for c in sorted(arms["context"].unique()):
        y = (arms["context"] == c).astype(float).to_numpy()
        r = {}
        for nm, X in [("R2_on_study", S), ("R2_on_study_model", SM)]:
            beta = np.linalg.lstsq(X, y, rcond=None)[0]
            r[nm] = 1 - np.sum((y - X @ beta) ** 2) / np.sum((y - y.mean()) ** 2)
        sub = arms[arms.context == c]
        single = [s for s in sub.study.unique() if arms[arms.study == s].context.nunique() == 1]
        out.append(dict(context=c, n_arms=len(sub), n_studies=sub.study.nunique(), n_models=sub.model.nunique(),
                        n_single_context_studies=len(single), **{k: round(v, 3) for k, v in r.items()}))
    return pd.DataFrame(out)


def study_graph_components(arms: pd.DataFrame) -> dict:
    """研究共现图的连通分量：同一分量内的环境对比在“研究固定效应”下可估计。"""
    ctxs = sorted(arms["context"].unique())
    parent = {c: c for c in ctxs}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for _, g in arms.groupby("study"):
        cs = sorted(g["context"].unique())
        for c in cs[1:]:
            parent[find(c)] = find(cs[0])
    return {c: find(c) for c in ctxs}


# ----------------------------------------------------------------------------
# 2. 方差分解：交叉随机截距 REML（基因集合并或单基因）
# ----------------------------------------------------------------------------
def incidence(labels) -> np.ndarray:
    labels = np.asarray(labels)
    return np.equal.outer(labels, labels).astype(float)


def reml_vc(S: np.ndarray, G: int, Ks: list[np.ndarray], n_starts: int = 4, seed: int = SEED):
    """合并 G 个基因（每个基因自带截距、共享方差结构）的 REML。

    S = Σ_g y_g y_g'（n×n，y 为同一组臂上的基因 Z 向量）；Ks 为各随机效应的 Z Z'。
    V = Σ_k σ²_k K_k + σ²_e I。返回 dict(sigma2=[σ²_1..σ²_K], sigma2_e)。
    G=1 时就是单基因 REML。
    """
    # A Helmert contrast removes the gene-specific intercept. Its Gaussian
    # likelihood equals REML up to an additive constant. Normalize by G
    # and by the intercept-only variance to keep the optimizer well scaled.
    n = len(S)
    H = linalg.helmert(n)
    cross = H @ (S / G) @ H.T
    scale = np.trace(cross) / (n - 1)
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("REML requires positive within-gene variation")
    if not Ks:
        return {"sigma2": np.empty(0), "sigma2_e": scale}
    cross /= scale
    eye = np.eye(n - 1)
    kernels = np.array([H @ k @ H.T for k in Ks] + [eye])

    def objective(theta):
        cov = np.einsum("k,kij->ij", theta, kernels)
        fac = linalg.cho_factor(cov, lower=True, check_finite=False)
        inv = linalg.cho_solve(fac, eye, check_finite=False)
        logdet = 2 * np.log(np.diag(fac[0])).sum()
        value = logdet + np.einsum("ij,ji", inv, cross)
        gradient = np.einsum("ij,kji->k", inv - inv @ cross @ inv, kernels)
        return value, gradient

    rng = np.random.default_rng(seed)
    starts = [np.full(len(kernels), 1 / len(kernels))]
    starts.extend(rng.dirichlet(np.ones(len(kernels)), size=n_starts - 1))
    bounds = [(0, None)] * len(Ks) + [(1e-8, None)]
    fits = [optimize.minimize(objective, start, jac=True, method="L-BFGS-B",
                              bounds=bounds, options={"ftol": 1e-12, "maxls": 50})
            for start in starts]
    valid = [fit for fit in fits if fit.success and np.isfinite(fit.fun)]
    if not valid:
        raise RuntimeError(f"REML optimization failed: {fits[0].message}")
    v = min(valid, key=lambda fit: fit.fun).x * scale
    return {"sigma2": v[:-1], "sigma2_e": v[-1]}


def pooled_S(Y: np.ndarray) -> tuple[np.ndarray, int]:
    """Y 为 genes × arms（无缺失）；返回 S 与 G。"""
    Y = np.asarray(Y, float)
    return Y.T @ Y, Y.shape[0]


def variance_partition(Y: np.ndarray, factors: dict[str, np.ndarray]) -> pd.DataFrame:
    """随机效应方差分解 + 共性分析（commonality / variation partitioning）。

    对所有非空因素子集各拟合一次合并 REML，定义 R²(子集) = 1 - σ²_e(子集) / σ²_total，
    σ²_total 为只含截距模型的 σ²_e。输出三类行：
      VC_*  ：完整模型的方差分量及其占比；
      R2_*  ：各子集模型解释的比例；
      CA_*  ：三因素时的 7 个 Venn 分量。CA_环境 = 环境独有；CA_环境∩研究 = 环境与研究共享、
              子集模型残差变化的重叠项。分量可以为负（抑制效应），照实报告。
    """
    S, G = pooled_S(Y)
    names = list(factors)
    K = {k: incidence(v) for k, v in factors.items()}
    total = reml_vc(S, G, [])["sigma2_e"]
    r2 = {}
    full_fit = None
    for r in range(1, len(names) + 1):
        for sub in itertools.combinations(names, r):
            fit = reml_vc(S, G, [K[k] for k in sub])
            r2[sub] = 1 - fit["sigma2_e"] / total
            if r == len(names):
                full_fit = fit
    rows = []
    tot_full = full_fit["sigma2"].sum() + full_fit["sigma2_e"]
    for k, v in zip(names, full_fit["sigma2"]):
        rows.append(dict(component=f"VC_{k}", value=v, share=v / tot_full))
    rows.append(dict(component="VC_residual", value=full_fit["sigma2_e"], share=full_fit["sigma2_e"] / tot_full))
    for sub, v in r2.items():
        rows.append(dict(component="R2_" + "+".join(sub), value=v, share=v))
    if len(names) == 3:
        a, b, c = names

        def R(*s):
            return r2[tuple(n for n in names if n in s)] if s else 0.0

        ca = {
            f"CA_{a}": R(a, b, c) - R(b, c),
            f"CA_{b}": R(a, b, c) - R(a, c),
            f"CA_{c}": R(a, b, c) - R(a, b),
            f"CA_{a}∩{b}": R(a, c) + R(b, c) - R(c) - R(a, b, c),
            f"CA_{a}∩{c}": R(a, b) + R(b, c) - R(b) - R(a, b, c),
            f"CA_{b}∩{c}": R(a, b) + R(a, c) - R(a) - R(a, b, c),
            f"CA_{a}∩{b}∩{c}": R(a) + R(b) + R(c) - R(a, b) - R(a, c) - R(b, c) + R(a, b, c),
            "CA_unexplained": 1 - R(a, b, c),
        }
        rows += [dict(component=k, value=v, share=v) for k, v in ca.items()]
    return pd.DataFrame(rows)
