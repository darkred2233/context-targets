"""CM-025 sensitivity, figures and independent JAVELIN CD8-PFS evaluation."""

from importlib import import_module

import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter

from causal_utils import SEED, km_rmst, ols_hc1, rmst_pseudo

core = import_module("11b_causal_c1_cm025_analysis")
OUT = core.OUT
ROOT = core.ROOT
FIG = ROOT / "results/figures/causal"
FIG.mkdir(parents=True, exist_ok=True)
COLORS = ["#a64c2e", "#176b78"]


def external():
    book = ROOT / "data_raw/clinical_icb/JAVELIN_101/Motzer_2020_S1-S21.xlsx"
    w = openpyxl.load_workbook(book, read_only=True, data_only=True)
    it = iter(w["S11_Clinical_data"].values)
    next(it)
    clinical = pd.DataFrame(it, columns=next(it)).set_index("ID")
    it = iter(w["S13_Gene_expression_TPM"].values)
    next(it)
    ids = list(next(it))[1:]
    wanted = {"CD8A", "CD8B", "CD3D", "CD3E", "CD3G"}
    scores = {}
    for gene, *values in it:
        if gene in wanted:
            scores[gene] = pd.Series(values, index=ids, dtype=float).dropna()
        if len(scores) == len(wanted):
            break
    w.close()
    assert set(scores) == wanted and clinical.index.is_unique
    gene_expr = pd.DataFrame(scores)
    d = (
        clinical.join(gene_expr, how="inner")
        .dropna(subset=list(wanted) + ["PFS_P", "PFS_P_CNSR", "AGE", "SEX", "TRT01P"])
        .copy()
    )
    s = d[sorted(wanted)]
    score = ((s - s.mean()) / s.std()).mean(axis=1)
    d["cd8"] = (score - score.mean()) / score.std()
    d["tx"] = d.TRT01P.map({"Avelumab+Axitinib": 1, "Sunitinib": 0})
    d["event"] = 1 - d.PFS_P_CNSR  # JAVELIN CNSR: 1=censored, 0=event
    assert d.tx.notna().all() and set(d.event.unique()) == {0, 1}
    d["tx_cd8"] = d.tx * d.cd8
    d["age"] = (d.AGE - d.AGE.mean()) / d.AGE.std()
    d["male"] = d.SEX.map({"M": 1, "F": 0})
    fit = CoxPHFitter().fit(
        d[["PFS_P", "event", "tx", "cd8", "tx_cd8", "age", "male"]], "PFS_P", "event"
    )
    eff = fit.summary.loc["tx_cd8"]
    rows = []
    for arm, g in d.groupby("TRT01P"):
        rows.append(
            dict(
                arm=arm,
                n=len(g),
                events=int(g.event.sum()),
                median_pfs=core.km_median(g.PFS_P.to_numpy(), g.event.to_numpy()),
            )
        )
    pd.DataFrame(rows).to_csv(OUT / "c1_external_javelin_arms.csv", index=False)
    pd.DataFrame(
        [
            dict(
                trial="JAVELIN Renal 101",
                endpoint="PFS",
                n=len(d),
                events=d.event.sum(),
                interaction_hr=eff["exp(coef)"],
                ci_low=eff["exp(coef) lower 95%"],
                ci_high=eff["exp(coef) upper 95%"],
                p=eff.p,
            )
        ]
    ).to_csv(OUT / "c1_external_javelin_h1.csv", index=False)


def main():
    d = pd.read_csv(OUT / "c1_cm025_analysis_set.csv").merge(
        pd.read_csv(OUT / "c1_cm025_outcomes_LOCKED.csv"),
        on="patient_id",
        validate="one_to_one",
    )
    h = (
        18
        if d.assign(at24=d.os_m >= 24).groupby("nivo").at24.mean().min() < 0.1
        else 24
    )
    w = next((ROOT / "data_raw/clinical_icb/Braun_2020").glob("*.xlsx"))
    raw = pd.read_excel(w, sheet_name=0, skiprows=1).query("Cohort=='CM-025'").copy()
    raw["included"] = raw.SUBJID.isin(d.patient_id)
    raw.groupby("Arm").included.agg(["size", "sum", "mean"]).to_csv(
        OUT / "c1_rna_coverage.csv"
    )
    rows = []
    fig, ax = plt.subplots(figsize=(6.1, 4.4), layout="constrained")
    for arm, g in d.groupby("nivo"):
        name = ["Everolimus", "Nivolumab"][arm]
        km = KaplanMeierFitter().fit(g.os_m, g.os_event, label=name)
        km.plot_survival_function(ax=ax, color=COLORS[arm], ci_alpha=0.12)
        rows.append(
            dict(
                arm=name,
                n=len(g),
                deaths=g.os_event.sum(),
                median_os=km.median_survival_time_,
                rmst=km_rmst(g.os_m, g.os_event, h),
                at_risk_24=(g.os_m >= 24).mean(),
                orr_responses=g.orr.sum(),
                orr_measured=g.orr.count(),
                orr_missing=g.orr.isna().sum(),
            )
        )
    ax.set(
        xlabel="Months since randomization",
        ylabel="Overall survival probability",
        ylim=(0, 1.02),
    )
    ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(FIG / "S-C1a_cm025_km.png", dpi=190)
    plt.close(fig)
    pd.DataFrame(rows).to_csv(OUT / "c1_step2_outcome_audit.csv", index=False)
    balance = pd.read_csv(OUT / "c1_step1_balance.csv")
    extra = balance.loc[balance.smd.abs() > 0.1, "variable"]
    full = list(
        dict.fromkeys(core.COVARS + [v for v in extra if v not in ["cd8", core.STRATA]])
    )
    sens = []
    for label, subset, covs, strata, end in [
        ("primary", d, core.COVARS, True, "os"),
        ("unadjusted", d, [], False, "os"),
        ("high_SMD_complete_reference", d.dropna(subset=full), core.COVARS, True, "os"),
        ("high_SMD_adjusted", d, full, True, "os"),
        ("secondary_endpoint", d, core.COVARS, True, "pfs"),
    ]:
        sens.append(
            dict(
                model=label,
                endpoint=end,
                **core.cox_interaction(subset, "cd8", covs, strata, end),
            )
        )
    pd.DataFrame(sens).to_csv(OUT / "c1_h1_cox_sensitivity.csv", index=False)
    g = d.dropna(subset=core.COVARS).copy()
    risk = pd.get_dummies(g.mskcc_int, drop_first=True, dtype=float)
    X = np.column_stack(
        [np.ones(len(g)), g.nivo, g.cd8, g.nivo * g.cd8, g[core.COVARS], risk]
    )
    sens = []
    for horizon in [18, 24, 30]:
        y = rmst_pseudo(g.os_m, g.os_event, horizon, g.nivo)
        r = ols_hc1(y, X).iloc[3]
        sens.append(
            dict(
                horizon=horizon,
                n=len(g),
                estimate=r.estimate,
                ci_low=r.estimate - 1.96 * r.se,
                ci_high=r.estimate + 1.96 * r.se,
                p=r.p,
            )
        )
    pd.DataFrame(sens).to_csv(OUT / "c1_h1_rmst_sensitivity.csv", index=False)
    rng = np.random.default_rng(SEED)
    rows = []
    for level, sub in g.groupby(
        pd.qcut(g.cd8, 3, labels=["Low", "Middle", "High"]), observed=True
    ):
        means = []
        boots = []
        for arm, a in sub.groupby("nivo"):
            times = a.os_m.to_numpy()
            events = a.os_event.to_numpy()
            means.append(km_rmst(times, events, h))
            boots.append(
                [
                    km_rmst(times[ix], events[ix], h)
                    for ix in rng.integers(0, len(a), (2000, len(a)))
                ]
            )
        lo, hi = np.quantile(np.subtract(boots[1], boots[0]), [0.025, 0.975])
        rows.append(
            dict(
                cd8_tertile=level,
                n=len(sub),
                n_nivo=int(sub.nivo.sum()),
                estimate=means[1] - means[0],
                ci_low=lo,
                ci_high=hi,
            )
        )
    tab = pd.DataFrame(rows)
    tab.to_csv(OUT / "c1_h1_tertile_rmst.csv", index=False)
    fig, ax = plt.subplots(figsize=(6.4, 2.7), layout="constrained")
    ax.axvline(0, color="0.65", lw=1)
    ax.errorbar(
        tab.estimate,
        np.arange(3),
        xerr=[tab.estimate - tab.ci_low, tab.ci_high - tab.estimate],
        fmt="o",
        color=COLORS[1],
        capsize=3,
    )
    ax.set(
        yticks=np.arange(3),
        yticklabels=[
            f"CD8 {v.lower()}  (n={n})" for v, n in zip(tab.cd8_tertile, tab.n)
        ],
        xlabel=f"{h}-month RMST difference (months), nivolumab minus everolimus",
    )
    ax.invert_yaxis()
    ax.spines[["right", "top", "left"]].set_visible(False)
    fig.savefig(FIG / "S-C1b_cd8_tertiles.png", dpi=190)
    plt.close(fig)
    external()


if __name__ == "__main__":
    main()
