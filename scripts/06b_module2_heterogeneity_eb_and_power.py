"""Train-only heterogeneity shrinkage, paired inference and balanced-design power."""

import itertools
import numpy as np
import pandas as pd
from scipy import stats, optimize, linalg
import matplotlib.pyplot as plt
from immune_audit_common import ROOT, OUT, POOL, load_data, z, legacy, save


def rho(a, b):
    d = pd.concat([a, b], axis=1).dropna()
    return (
        stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1]).statistic
        if len(d) > 2 and d.nunique().min() > 1
        else np.nan
    )


def bench(base):
    wide, meta, med, dm = load_data(base)
    core = meta[meta.qc_tier.eq("CORE_GENOMEWIDE")]
    arms = []
    cols = {}
    for (context, st, m), g in core.groupby(
        ["refined_context", "study_id", "model_key"]
    ):
        key = f"{context}__{st}__{m}"
        v = z(wide[g.screen_id].mean(axis=1))
        cols[key] = legacy.resid_intrinsic(v, dm)[0]
        arms.append(dict(context=context, study_id=st, model_key=m, key=key))
    mat = pd.DataFrame(cols)
    am = pd.DataFrame(arms)
    out = []
    aud = []
    nctx = am.groupby("context").study_id.nunique()
    for fold in ["strict", "study_only"]:
        for row in am[
            am.context.isin([c for c in POOL if nctx.get(c, 0) >= 2])
        ].itertuples():
            c = row.context
            test_study = row.study_id
            test_mkey = row.model_key
            tr_all = am[(am.study_id != test_study) & am.context.isin(POOL)]
            assert test_study not in set(tr_all["study_id"])
            if fold == "strict":
                tr_all = tr_all[tr_all.model_key != test_mkey]
                assert test_mkey not in set(tr_all["model_key"])
            g = tr_all[tr_all.context.eq(c)]
            if g.empty:
                continue
            target = z(
                pd.concat(
                    [z(mat[h.key].mean(axis=1)) for _, h in g.groupby("study_id")],
                    axis=1,
                ).mean(axis=1)
            )
            ctx = pd.DataFrame(
                {k: z(mat[h.key].mean(axis=1)) for k, h in tr_all.groupby("context")}
            )
            glob = z(ctx.mean(axis=1))
            other = z(ctx.drop(columns=c).mean(axis=1))
            diff = target - other
            d = diff.abs()
            sig = 1.4826 * (diff - diff.median()).abs().median()
            k = g.study_id.nunique()
            eff = k + 0.5 * (len(g) - k)
            w = (1 - 2.0 * sig**2 / (d**2 + 1e-12)).clip(lower=0) * (
                0.75 if k == 1 else 0.90
            )
            fixed = eff / (eff + 2)
            preds = {
                "Het_EB": w * target + (1 - w) * glob,
                "Fixed_EB": fixed * target + (1 - fixed) * glob,
                "Context_Matched": target,
                "Global_Immune_Avg": glob,
                "Other_contexts": other,
                "Standard_Kolde_RRA": legacy.kolde_rra_score(mat[tr_all.key]),
            }
            eligible = med[med > -0.6].index.intersection(diff.dropna().index)
            high = d.loc[eligible].nlargest(500).index
            extreme = (
                pd.concat([target.abs(), other.abs()], axis=1)
                .max(axis=1)
                .reindex(eligible)
                .nlargest(200)
                .index
            )
            conflict = rho(target.loc[extreme], other.loc[extreme])
            within = [
                rho(mat[a].reindex(eligible), mat[b].reindex(eligible))
                for a, b in itertools.combinations(g.key, 2)
            ]
            wr = np.mean(within) if within else np.nan
            meta0 = dict(
                fold=fold, arm=row.key, context=c, study=test_study, model=test_mkey
            )
            aud.append(
                dict(
                    **meta0,
                    train_arms=len(g),
                    train_studies=k,
                    excluded_model=test_mkey not in set(tr_all.model_key),
                    sigma=sig,
                    lambda_fixed=2,
                    cap=0.75 if k == 1 else 0.90,
                    extreme_rho=conflict,
                    within_rho=wr,
                    cai=wr - conflict,
                    train_ids="|".join(tr_all.key),
                )
            )
            y = mat[row.key]
            shared = eligible.intersection(y.dropna().index).intersection(
                pd.DataFrame(preds).dropna().index
            )
            for name, p in preds.items():
                y0 = y.loc[shared]
                s = p.loc[shared]
                top = s.nsmallest(50).index
                yt = y0.loc[top]
                hi = high.intersection(shared)
                ph = s.loc[hi]
                yh = y.loc[hi]
                h = (
                    p.loc[high]
                    .dropna()
                    .nsmallest(50)
                    .index.intersection(y.dropna().index)
                )
                dz = yh - other.loc[hi]
                ds = ph - other.loc[hi]
                delta_top = (
                    (p - other)
                    .reindex(high)
                    .dropna()
                    .nsmallest(50)
                    .index.intersection(hi)
                )
                hit = (yt <= -2).mean()
                bf = (yt >= 2).mean()
                out.append(
                    dict(
                        **meta0,
                        method=name,
                        n=len(y0),
                        n_high=len(hi),
                        n_high_top50=len(h),
                        n_delta_top50=len(delta_top),
                        top50_mean_z=yt.mean(),
                        top50_hit_rate=hit,
                        top50_backfire_rate=bf,
                        auprc_z2=legacy.compute_auprc(
                            (y0.values <= -2).astype(int), -s.values
                        ),
                        u1=hit - bf,
                        u2=hit - 2 * bf,
                        high_rho=rho(ph, yh),
                        high_top50_z=y.loc[h].mean(),
                        high_top50_backfire=(y.loc[h] >= 2).mean(),
                        delta_rho=(
                            rho(ds, dz) if name != "Standard_Kolde_RRA" else np.nan
                        ),
                        delta_top50=(
                            dz.loc[delta_top].mean()
                            if name not in ["Standard_Kolde_RRA", "Other_contexts"]
                            else np.nan
                        ),
                    )
                )
    return pd.DataFrame(out), pd.DataFrame(aud)


def reml(y, study, ctx):
    # Crossed random intercepts REML; Satterthwaite df using expected REML information
    # on the active variance components, allowing an exact zero at the boundary.
    n = len(y)
    one = np.ones(n)
    A = np.array(
        [np.equal.outer(study, study), np.equal.outer(ctx, ctx), np.eye(n)], float
    )

    def info(v):
        V = np.tensordot(v, A, axes=1)
        fac = linalg.cho_factor(V)
        vi = linalg.cho_solve(fac, np.eye(n))
        h = vi @ one
        vb = 1 / (one @ h)
        P = vi - np.outer(h, h) * vb
        return 2 * np.log(np.diag(fac[0])).sum() - np.log(vb) + y @ P @ y, vb, h, P

    scale = max(np.var(y), 1e-9)
    fits = []
    for start in [[0.25, 0.25, 0.5], [0, 0, 1], [0.05, 0.6, 0.35]]:
        f = optimize.minimize(
            lambda v: info(v * scale)[0],
            start,
            bounds=[(0, None), (0, None), (1e-8, None)],
            method="L-BFGS-B",
        )
        if f.success:
            fits.append(f)
    if not fits:
        raise RuntimeError("REML failed")
    best = min(fits, key=lambda f: f.fun)
    v = best.x * scale
    _, vb, h, P = info(v)
    beta = vb * h @ y
    AA = A[best.x > 1e-7]
    dv = np.array([vb**2 * h @ a @ h for a in AA])
    B = [P @ a for a in AA]
    I = 0.5 * np.array([[np.trace(a @ b) for b in B] for a in B])
    df = 2 * vb**2 / (dv @ np.linalg.pinv(I) @ dv)
    se = np.sqrt(vb)
    q = stats.t.ppf(0.975, df)
    return dict(
        beta=beta,
        se=se,
        df=df,
        lo=beta - q * se,
        hi=beta + q * se,
        p=2 * stats.t.sf(abs(beta / se), df),
        study_var=v[0],
        context_var=v[1],
        error_var=v[2],
        boundary=bool((best.x[:2] < 1e-7).any()),
    )


def infer(data, audit, prefix):
    rng = np.random.default_rng(20261201)
    pairs = []
    mixed = []
    sim = []
    align = []
    metrics = [
        "top50_mean_z",
        "top50_hit_rate",
        "top50_backfire_rate",
        "auprc_z2",
        "u1",
        "u2",
    ]
    for fold, sub in data.groupby("fold"):
        for metric in metrics:
            wide = sub.pivot(
                index=["study", "context", "arm"], columns="method", values=metric
            )
            for comp in ["Global_Immune_Avg", "Standard_Kolde_RRA", "Fixed_EB"]:
                diff = (wide.Het_EB - wide[comp]).rename("diff").reset_index()
                ds = diff.groupby("study")["diff"].mean().to_numpy()
                sv = np.abs((rng.choice([-1, 1], (10000, len(ds))) * ds).mean(axis=1))
                pairs.append(
                    dict(
                        fold=fold,
                        metric=metric,
                        comp=comp,
                        n=len(ds),
                        arm_delta=diff["diff"].mean(),
                        study_delta=ds.mean(),
                        wilcoxon=(
                            stats.wilcoxon(np.round(ds, 12)).pvalue if np.any(ds) else 1
                        ),
                        flip_p=(1 + (sv >= abs(ds.mean()) - 1e-14).sum()) / 10001,
                    )
                )
                if fold != "strict" or comp != "Global_Immune_Avg":
                    continue
                model = reml(
                    diff["diff"].to_numpy(),
                    diff.study.to_numpy(),
                    diff.context.to_numpy(),
                )
                mixed.append(dict(metric=metric, **model))
                if metric != "top50_mean_z":
                    continue
                a = diff.merge(
                    audit[audit.fold == fold],
                    on=["arm", "study", "context"],
                    validate="one_to_one",
                )
                for unit, frame in [
                    ("arm", a),
                    (
                        "context",
                        a.groupby("context")[
                            ["diff", "cai", "extreme_rho", "within_rho"]
                        ].mean(),
                    ),
                    (
                        "study",
                        a.groupby("study")[
                            ["diff", "cai", "extreme_rho", "within_rho"]
                        ].mean(),
                    ),
                ]:
                    for var in ["cai", "extreme_rho", "within_rho"]:
                        b = frame[[var, "diff"]].dropna()
                        rs = stats.spearmanr(b[var], b["diff"])
                        align.append(
                            dict(
                                unit=unit,
                                feature=var,
                                n=len(b),
                                rho=rs.statistic,
                                p=rs.pvalue,
                            )
                        )
                for effect in [-0.15, -0.25, -0.35]:
                    for k in [2, 3, 4, 5, 6, 8, 10]:
                        # Five randomly sampled contexts, K independent studies/context, two arms/study.
                        # Balanced design: one-sample t on five context means is exact under the null.
                        x = (
                            effect
                            + rng.normal(
                                0, np.sqrt(model["context_var"]), (2000, 5, 1, 1)
                            )
                            + rng.normal(
                                0, np.sqrt(model["study_var"]), (2000, 5, k, 1)
                            )
                            + rng.normal(
                                0, np.sqrt(model["error_var"]), (2000, 5, k, 2)
                            )
                        )
                        means = x.mean(axis=(2, 3))
                        test = stats.ttest_1samp(means, 0, axis=1)
                        hits = int((test.pvalue < 0.05).sum())
                        ci = stats.binomtest(hits, 2000).proportion_ci()
                        sim.append(
                            dict(
                                effect=effect,
                                k=k,
                                total=5 * k,
                                arms_per_study=2,
                                power=hits / 2000,
                                lo=ci.low,
                                hi=ci.high,
                            )
                        )
    for rows, n in [
        (pairs, "paired"),
        (mixed, "lmm"),
        (sim, "power"),
        (align, "alignment"),
    ]:
        save(rows, prefix + "m2_" + n + ".csv")
    if not prefix:
        fig, ax = plt.subplots(figsize=(6, 3.8))
        for e, g in pd.DataFrame(sim).groupby("effect"):
            ax.plot(g.total, g.power, "o-", label=f"{e:.2f}")
            ax.fill_between(g.total, g.lo, g.hi, alpha=0.10)
        ax.axhline(0.8, color="gray", ls="--")
        ax.set(
            xlabel="Independent studies across five contexts",
            ylabel="Two-sided power",
            ylim=(0, 1),
        )
        ax.legend(title="Target effect")
        fig.tight_layout()
        fig.savefig(OUT / "power.png", dpi=160)
        plt.close(fig)


if __name__ == "__main__":
    import sys

    for base in (["uniform_qc"] if "--uniform-qc" in sys.argv else [True, False]):
        p = "uniform_qc_" if base == "uniform_qc" else "baseline_" if base else ""
        d, a = bench(base)
        save(d, p + "m2_arms.csv")
        save(a, p + "m2_training.csv")
        save(
            d.groupby(["fold", "context", "method"])
            .mean(numeric_only=True)
            .reset_index(),
            p + "m2_context.csv",
        )
        infer(d, a, p)
