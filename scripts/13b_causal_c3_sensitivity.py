"""DoubleML PLR sensitivity, lineage benchmark, overlap and full switch evidence table."""

from importlib import import_module
import argparse
import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_config
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import KFold

import doubleml as dml
from causal_utils import SEED

base = import_module("13_causal_c3_depmap_dml")
OUT = base.OUT


def sensitivity(y, a, xc, gene, switch):
    f = pd.concat([y.rename("y"), a.rename("a"), xc], axis=1).dropna()
    cols = list(xc.columns)
    data = dml.DoubleMLData(f, "y", "a", x_cols=cols)
    ml = HistGradientBoostingRegressor(
        max_iter=80,
        learning_rate=0.05,
        max_leaf_nodes=15,
        min_samples_leaf=20,
        random_state=SEED,
    )
    fit = dml.DoubleMLPLR(data, ml, ml, n_folds=5, n_rep=3, draw_sample_splitting=False)
    splits = [
        list(KFold(5, shuffle=True, random_state=SEED + r).split(f)) for r in range(3)
    ]
    fit.set_sample_splitting(splits)
    fit.fit()
    fit.sensitivity_analysis(cf_y=0.03, cf_d=0.03, rho=1.0)
    pars = fit.sensitivity_params
    bench = fit.sensitivity_benchmark([c for c in cols if c.startswith("Lin_")]).iloc[0]
    out = dict(
        gene=gene,
        switch=switch,
        n=len(f),
        theta=fit.coef[0],
        rv=pars["rv"][0],
        rva=pars["rva"][0],
        ci_lower_3pct=pars["ci"]["lower"][0],
        ci_upper_3pct=pars["ci"]["upper"][0],
    )
    for k, v in bench.items():
        out["lineage_" + k] = v
    # Map the joint lineage benchmark to a worst-case confounder on this contrast.
    fit.sensitivity_analysis(
        cf_y=float(np.clip(bench.cf_y, 0, 0.999999)),
        cf_d=float(np.clip(bench.cf_d, 0, 0.999999)),
        rho=1.0,
    )
    limits = fit.sensitivity_params["ci"]
    out["lineage_strength_ci_lower"] = limits["lower"][0]
    out["lineage_strength_ci_upper"] = limits["upper"][0]
    out["robust_at_lineage_strength"] = bool(
        limits["lower"][0] > 0 or limits["upper"][0] < 0
    )
    return out


def main(jobs):
    dm, mod, sigs, mut, arm, _, _ = base.load()
    lines = pd.read_csv(OUT / "c3_model_inventory.csv").model_id
    fs = base.build_features(lines, sigs, mut, arm)
    res = pd.read_csv(OUT / "c3_dml_switches.csv")
    nc = pd.read_csv(OUT / "c3_negative_controls.csv")
    summary = nc.groupby(["nc_type", "switch"]).t.agg(
        n="size",
        median="median",
        mad_sd=lambda x: 1.4826 * (x - x.median()).abs().median(),
        nominal_positives=lambda x: (x.abs() > 1.96).sum(),
    )
    summary.to_csv(OUT / "c3_null_calibration.csv")
    full = pd.read_csv(base.SW)
    overlap = []
    arguments = []
    selected = res[
        (res.fdr_calibrated < 0.05) & (res.fdr_dml < 0.05)
        | ((res.gene == "MAPK1") & (res.switch == "BRAF_Mut"))
    ]
    for f, r in res.groupby("switch"):
        pool = (
            fs.dropna(subset=[f])
            if f == "MSI_Score"
            else fs.dropna(subset=[k for k in res.switch.unique() if k != "MSI_Score"])
        )
        x = base.build_covariates(pool.index, mod, sigs, include_msi=f != "MSI_Score")
        for lin, idx in mod.loc[pool.index].groupby("OncotreeLineage").groups.items():
            vals = pool.loc[idx, f]
            overlap.append(
                dict(
                    switch=f,
                    lineage=lin,
                    n=len(vals),
                    exposed=(vals > 0).sum() if f.endswith("_Mut") else np.nan,
                    unique=vals.nunique(),
                    min=vals.min(),
                    max=vals.max(),
                )
            )
        for gene in selected.loc[selected.switch.eq(f), "gene"]:
            arguments.append((dm.loc[pool.index, gene], pool[f], x, gene, f))
    with parallel_config(backend="loky", inner_max_num_threads=1):
        out = Parallel(n_jobs=jobs, verbose=5)(
            delayed(sensitivity)(*a) for a in arguments
        )
    sens = pd.DataFrame(out)
    sens.to_csv(OUT / "c3_doubleml_sensitivity.csv", index=False)
    pd.DataFrame(overlap).to_csv(OUT / "c3_lineage_overlap.csv", index=False)
    ev = full[["gene", "switch", "switch_family", "disc_fdr", "val_replicated"]].merge(
        res[["gene", "switch", "fdr_dml", "fdr_calibrated", "sign_agrees_with_06"]],
        how="left",
        on=["gene", "switch"],
    )
    ev = ev.merge(
        sens[["gene", "switch", "ci_lower_3pct", "ci_upper_3pct", "rv", "rva"]],
        how="left",
        on=["gene", "switch"],
    )
    ev["grade"] = np.select(
        [
            ~ev.switch_family.isin(base.GENETIC_FAMILIES),
            ~ev.sign_agrees_with_06.eq(True),
            (ev.fdr_dml < 0.05) & (ev.fdr_calibrated < 0.05),
        ],
        [
            "expression_association",
            "direction_discordant_or_missing",
            "calibrated_conditional_association",
        ],
        default="discovery_association",
    )
    ev = ev.merge(
        sens[["gene", "switch", "robust_at_lineage_strength"]],
        how="left",
        on=["gene", "switch"],
    )
    strong = ev.grade.eq(
        "calibrated_conditional_association"
    ) & ev.robust_at_lineage_strength.eq(True)
    ev.loc[strong, "grade"] = "conditional_association_robust_to_lineage_benchmark"
    ev.to_csv(OUT / "c3_switch_evidence.csv", index=False)
    ifn = full.loc[full.switch.eq("IFN_Response"), ["gene", "disc_beta"]].copy()
    q = pd.read_csv(base.ROOT / "results/tables/module1/m1_screen_qc_audit_102.csv")
    screens = q.loc[
        q.refined_context.eq("Cytokine_IFNg")
        & q.qc_tier.eq("CORE_GENOMEWIDE")
        & ~q.control_arm.str.contains("Mutation:", na=False),
        "screen_id",
    ]
    z = pd.read_parquet(
        base.ROOT / "data_processed/layer1_crispr/immune_screens_zscore_matrix.parquet",
        columns=screens.tolist(),
    )
    ifn = ifn.merge(
        z.median(axis=1).rename("median_IFNg_screen_z"),
        left_on="gene",
        right_index=True,
        how="left",
    )
    ifn["direction_agrees"] = np.sign(ifn.disc_beta) == np.sign(
        ifn.median_IFNg_screen_z
    )
    ifn.to_csv(OUT / "c3_ifn_signature_perturbation_check.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=3)
    main(ap.parse_args().jobs)
