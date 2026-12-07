"""Study-level inference and Figure 3F–H for R1."""
from importlib import import_module
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

run = import_module("18_router_m1_gates_m2")
OUT, ROUTER, GLOB = run.OUT, run.ROUTER, run.GLOB


def signed_rank(d, alternative):
    d = d.dropna()
    if not len(d):
        return np.nan
    return wilcoxon(d, alternative=alternative).pvalue if d.ne(0).any() else 1.0


def interval(d):
    rng = np.random.default_rng(run.SEED)
    return np.percentile(rng.choice(d.to_numpy(), (5000, len(d))).mean(axis=1), [2.5, 97.5])


def read(name):
    return pd.read_csv(OUT / f"r1_{name}.csv")


def main():
    arms, tiers, alarms, stability = [read(k) for k in ["arms", "tiers", "alarm", "stability"]]
    primary = arms[arms.evaluation.eq("train_selected")]
    metrics = ["top50_mean_z", "top50_backfire_rate", "top50_hit_rate", "auprc_z2", "u1", "u2"]
    studies = primary.groupby(["fold", "study", "method"])[metrics + ["n_top_observed"]].mean()
    studies.to_csv(OUT / "r1_study_means.csv")
    primary.groupby(["fold", "context", "study", "method"])[metrics].mean().groupby(
        ["fold", "context", "method"]).mean().to_csv(OUT / "r1_context_summary.csv")
    rows, contrasts = [], []
    for fold, by_study in studies.groupby(level="fold"):
        for base in by_study.index.get_level_values("method").unique():
            if base == ROUTER:
                continue
            for metric in metrics:
                scores = by_study[metric].unstack("method")
                d = (scores[ROUTER] - scores[base]).dropna()
                lo, hi = interval(d)
                contrasts.append(dict(fold=fold, baseline=base, metric=metric, n_studies=len(d),
                                      difference=d.mean(), ci_low=lo, ci_high=hi,
                                      p_two_sided=signed_rank(d, "two-sided")))
        z = by_study.top50_mean_z.unstack("method")
        delta = z[ROUTER] - z[GLOB]
        lo, hi = interval(delta)
        n_arms = primary[primary.fold.eq(fold)].arm.nunique()
        rows.append(dict(fold=fold, endpoint="H1", n_studies=len(delta), n_arms=n_arms,
                         estimate=delta.mean(), ci_low=lo, ci_high=hi, decision="pass" if hi < .05 else "fail"))
        c = tiers[tiers.fold.eq(fold) & tiers.tier.eq("C")].dropna(subset=["rho_router", "rho_global"])
        d = (c.rho_router-c.rho_global).groupby(c.study).mean()
        p = signed_rank(d, "greater")
        rows.append(dict(fold=fold, endpoint="H2", n_studies=len(d), n_arms=len(c), estimate=d.mean(),
                         p=p, decision=("not_estimable" if d.empty else "pass" if p < .05 else "fail")))
        alarm = alarms[alarms.fold.eq(fold)].pivot(index=["study", "arm"], columns="group", values="rate").dropna()
        a = alarm.groupby("study").mean()
        d = a.alarm - a.non_alarm
        p = signed_rank(d, "greater")
        back = by_study.top50_backfire_rate.unstack("method").mean()
        ok = back[ROUTER] <= min(back["Fixed_EB"], back[GLOB])
        rows.append(dict(fold=fold, endpoint="H3", n_studies=len(a), n_arms=len(alarm), estimate=d.mean(),
                         alarm_rate=a.alarm.mean(), non_alarm_rate=a.non_alarm.mean(),
                         p=p, top50_constraint=ok, decision="pass" if p < .05 and ok else "fail"))
        j = stability[stability.fold.eq(fold)].pivot(index=["study", "arm"], columns="method", values="jaccard")
        d = (j[ROUTER] - j[GLOB]).dropna()
        rows.append(dict(fold=fold, endpoint="H4", n_studies=d.index.get_level_values("study").nunique(),
                         n_arms=len(d), estimate=d.mean(), decision="pass" if d.mean() > -.05 else "fail"))
        d = z[ROUTER] - z["Router_placebo"]
        rows.append(dict(fold=fold, endpoint="H5", n_studies=len(d), n_arms=n_arms, estimate=d.mean(),
                         p=signed_rank(d, "two-sided"), decision="descriptive"))
    pd.DataFrame(rows).to_csv(OUT / "r1_endpoints.csv", index=False)
    pd.DataFrame(contrasts).to_csv(OUT / "r1_study_contrasts.csv", index=False)
    plot(tiers, alarms, stability)


def plot(tiers, alarms, stability):
    t = tiers[tiers.fold.eq("strict")]
    a = alarms[alarms.fold.eq("strict")].pivot(index=["study", "arm"], columns="group", values="rate").dropna()
    a = a.groupby("study").mean() * 100
    j = stability[stability.fold.eq("strict")].groupby("method").jaccard.mean()
    fig, axes = plt.subplots(2, 2, figsize=(10.7, 7.1), layout="constrained")
    ax, bx, cx, dx = axes.ravel()
    order = ["S", "C", "A1", "A2"]
    counts = t.groupby("tier")[["n_train", "n_top50"]].mean().reindex(order)
    ax.axis("off")
    ax.set_title("F   Training tiers and Top-50 composition", loc="left")
    table = ax.table(cellText=[[k, f"{r.n_train:,.2f}", f"{r.n_top50:.2f}"] for k,r in counts.iterrows()],
                     colLabels=["Tier", "Genes per arm", "In Top 50"], cellLoc="center", loc="center")
    table.scale(.95, 1.65)
    ranks = t.dropna(subset=["rho_global","rho_router"]).groupby("tier")[["rho_global","rho_router"]].mean()
    x = np.arange(4)
    for col, offset, label, color in [("rho_global", -.13, "Global", "#8692a0"),
                                      ("rho_router", .13, "Router", "#13786d")]:
        bx.scatter(x+offset, ranks[col].reindex(order), c=color, label=label, s=45)
    bx.text(1, .01, "NE", ha="center")
    bx.axhline(0, color="grey", lw=.6)
    bx.set(xticks=x, xticklabels=order, ylabel="Mean within-arm Spearman")
    bx.set_title("G   Held-out ranking within each tier", loc="left")
    bx.legend(frameon=False)
    for _, row in a.iterrows():
        cx.plot([0, 1], [row.non_alarm, row.alarm], lw=.8, color="#c4cacf")
    cx.plot([0,1], [a.non_alarm.mean(),a.alarm.mean()], "o-", color="#126e67", lw=3)
    cx.set(xticks=[0,1], xticklabels=["No alarm", "Alarm"], xlim=(-.25,1.25), ylabel="Observed backfire (%)")
    cx.set_title("H   Backfire by study", loc="left")
    methods = [GLOB, "Fixed_EB", ROUTER, "Router_stable"]
    dx.barh(["Global", "Fixed EB", "Router", "Stable router"], j.loc[methods], color=["#8692a0","#b4b9bc","#16756d","#559c90"])
    for i, m in enumerate(methods):
        dx.text(j[m]+.01, i, f"{j[m]:.3f}", va="center", fontsize=9)
    dx.set(xlim=(0, 1), xlabel="Mean pairwise Jaccard (Top 50)")
    dx.set_title("H   Stability under study subsampling", loc="left")
    dest = run.ROOT / "results/figures/router"
    dest.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(dest / f"r1_strict_panels.{ext}", dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    main()
