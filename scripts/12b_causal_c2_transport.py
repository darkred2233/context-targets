"""Supplementary catalogue audit, descriptive meta-regression and strict design-weighted LOSO."""

import tarfile
import warnings
import pandas as pd
import numpy as np
from scipy.stats import wilcoxon
import statsmodels.formula.api as smf

from immune_audit_common import ROOT, legacy, z, load_data

OUT = ROOT / "results/tables/causal"
AUDIT = ROOT / "results/tables/december_audit"
RAW = ROOT / "data_raw/crispr_immune"


def search_catalogues():
    ic = pd.read_csv(RAW / "loso_expansion/ICRAFT/getGeneSummary.csv")
    qry = ic[ic.cellCategory.eq("cancer")].copy()
    qry["modelkey"] = qry.model.str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
    desc = (
        qry.studyName.fillna("")
        + " "
        + qry.condition.fillna("")
        + " "
        + qry.cocultureCelltype.fillna("")
    )
    ctl = desc.str.contains(r"CTL|cytotoxic T|OT-I|CD8|T cell|T-cell|TIL", case=False)
    qry["ctl"] = (qry.invivoInvitro != "invivo") & ctl
    qry["vivo"] = qry.invivoInvitro.eq("invivo")
    rows = []
    counts = []

    def collect(frame, cat, raw_n):
        n = 0
        for (pm, model), g in frame.groupby(["pubmedId", "modelkey"]):
            a, b = g[g.ctl], g[g.vivo]
            if len(a) and len(b):
                n += 1
                for v, rr in [("CTL_text_match", a), ("in_vivo_text_match", b)]:
                    for row in rr.itertuples():
                        rows.append(
                            dict(
                                catalogue=cat,
                                study=pm,
                                model=model,
                                contrast=v,
                                screen=row.icraftId,
                                description=row.studyName,
                            )
                        )
        counts.append(dict(catalogue=cat, records=raw_n, matched_study_models=n))

    collect(qry, "ICRAFT", len(ic))
    for f in sorted(RAW.glob("*screens.tar.gz")):
        with tarfile.open(f) as t:
            ent = next(m for m in t if "SCREEN_INDEX" in m.name)
            a = pd.read_csv(t.extractfile(ent), sep="\t")
        a["pubmedId"] = a.SOURCE_ID
        a["modelkey"] = (
            a.CELL_LINE.fillna("").str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
        )
        a["icraftId"] = a["#SCREEN_ID"]
        a["studyName"] = (
            a[["CONDITION_NAME", "EXPERIMENTAL_SETUP", "PHENOTYPE"]]
            .fillna("")
            .agg(" | ".join, axis=1)
        )
        a["ctl"] = a.studyName.str.contains(
            r"cytotoxic T|\bCTLs?\b|CD8.{0,6}T|OT-I", case=False
        )
        a["vivo"] = a.studyName.str.contains(
            r"in vivo|allograft|xenograft|BALB/c|C57BL|NSG|NCG|syngeneic", case=False
        )
        collect(a[a.modelkey.ne("")], f.name.split("-ALL-")[1].split("-2.")[0], len(a))
    pd.DataFrame(rows).to_csv(OUT / "c2_catalogue_matches.csv", index=False)
    pd.DataFrame(counts).to_csv(OUT / "c2_catalogue_coverage.csv", index=False)


def metareg():
    a = pd.read_csv(OUT / "c2_mechanism_arms.csv")
    rows = []
    for axis, t in a.groupby("axis"):
        g = t.dropna().copy()
        with warnings.catch_warnings(record=True) as ws:
            fit = smf.mixedlm(
                "gene_set_mean ~ design_feature + strength", g, groups=g.study_id
            ).fit(method="powell", reml=True)
        rows.append(
            dict(
                axis=axis,
                arms=len(g),
                studies=g.study_id.nunique(),
                design_coefficient=fit.params.design_feature,
                strength_coefficient=fit.params.strength,
                study_variance=fit.cov_re.iloc[0, 0],
                converged=fit.converged,
                numerical_warnings=" | ".join(str(w.message) for w in ws),
            )
        )
    pd.DataFrame(rows).to_csv(OUT / "c2_meta_regression.csv", index=False)


def transport():
    zmat, meta, med, dm = load_data()
    q = meta[meta.qc_tier.eq("CORE_GENOMEWIDE")]
    mats = {}
    sets = {}
    for (ctx, study, model), g in q.groupby(
        ["refined_context", "study_id", "model_key"]
    ):
        arm = "__".join((ctx, study, model))
        mats[arm] = legacy.resid_intrinsic(z(zmat[g.screen_id].mean(axis=1)), dm)[0]
        sets[arm] = (set(g.species.dropna()), set(g.raw_score_type.dropna()))
    mat = pd.DataFrame(mats)
    folds = pd.read_csv(AUDIT / "m2_training.csv").query("fold=='strict'")
    original = (
        pd.read_csv(AUDIT / "m2_arms.csv")
        .query("fold=='strict' and method=='Fixed_EB'")
        .set_index("arm")
    )
    rows = []
    for r in folds.itertuples():
        train = r.train_ids.split("|")
        meta_tr = pd.DataFrame(
            [t.split("__") for t in train],
            columns=["ctx", "study", "model"],
            index=train,
        )
        assert (
            not meta_tr.study.eq(r.study).any() and not meta_tr.model.eq(r.model).any()
        )
        match = meta_tr[meta_tr.ctx.eq(r.context)]
        ctx = pd.DataFrame(
            {c: z(mat[g.index].mean(axis=1)) for c, g in meta_tr.groupby("ctx")}
        )
        global_pred = z(ctx.mean(axis=1))
        other = z(ctx.drop(columns=r.context).mean(axis=1))
        studies = {}
        weights = {}
        for study, g in match.groupby("study"):
            studies[study] = z(mat[g.index].mean(axis=1))
            # Only design metadata available before any target outcome is measured.
            weights[study] = np.mean(
                [
                    1
                    + int(bool(sets[r.arm][0] & sets[arm][0]))
                    + int(bool(sets[r.arm][1] & sets[arm][1]))
                    for arm in g.index
                ]
            )
        scores = pd.DataFrame(studies)
        weights = pd.Series(weights)
        target = z(scores.mean(axis=1))
        target_weighted = z(
            scores.mul(weights).sum(axis=1, min_count=1)
            / scores.notna().mul(weights).sum(axis=1)
        )
        eff = len(studies) + 0.5 * (len(match) - len(studies))
        coef = eff / (2 + eff)
        ref = coef * target + (1 - coef) * global_pred
        new = coef * target_weighted + (1 - coef) * global_pred
        common = (
            med[med > -0.6]
            .index.intersection(other.dropna().index)
            .intersection(ref.dropna().index)
            .intersection(new.dropna().index)
            .intersection(mat[r.arm].dropna().index)
        )
        # Use precisely the original common gene universe including all baseline method masks.
        rra = legacy.kolde_rra_score(mat[train])
        common = common.intersection(rra.dropna().index)
        for method, pred in [("Fixed_EB", ref), ("Design_weighted_EB", new)]:
            top = pred.loc[common].nsmallest(50).index
            v = mat.loc[top, r.arm]
            rows.append(
                dict(
                    arm=r.arm,
                    study=r.study,
                    context=r.context,
                    model=r.model,
                    method=method,
                    n=len(common),
                    mean_z=v.mean(),
                    reverse_rate=(v >= 2).mean(),
                    sensitizer_rate=(v <= -2).mean(),
                    original_fixed_z=original.loc[r.arm, "top50_mean_z"],
                )
            )
    tab = pd.DataFrame(rows)
    baseline = tab[tab.method.eq("Fixed_EB")]
    assert len(baseline) == 38 and np.allclose(
        baseline.mean_z, baseline.original_fixed_z, atol=2e-5
    )
    tab.to_csv(OUT / "c2_transport_loso_arms.csv", index=False)
    rows = []
    for metric in ["mean_z", "reverse_rate", "sensitizer_rate"]:
        pair = tab.groupby(["study", "method"])[metric].mean().unstack()
        diff = pair.Design_weighted_EB - pair.Fixed_EB
        rows.append(
            dict(
                metric=metric,
                studies=len(pair),
                delta=diff.mean(),
                p_paired=wilcoxon(diff).pvalue if diff.abs().sum() else 1,
            )
        )
    pd.DataFrame(rows).to_csv(OUT / "c2_transport_loso_paired.csv", index=False)


if __name__ == "__main__":
    search_catalogues()
    metareg()
    transport()
