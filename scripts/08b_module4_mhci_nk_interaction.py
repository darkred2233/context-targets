"""Baseline ICB cohort analysis. Freeze gene sets, exposures and endpoints before fitting."""

import importlib
from pathlib import Path
import tarfile
import warnings
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy import stats
import anndata as ad
import rdata
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceWarning
import statsmodels.api as sm
import statsmodels.formula.api as smf
from immune_audit_common import ROOT, OUT, save

raw = ROOT / "data_raw/clinical_icb"
proc = ROOT / "data_processed/layer3_clinical_icb"
MHC = ["B2M", "HLA-A", "HLA-B", "HLA-C"]
SIG = {
    "nk": "NCR1 NCR3 KLRF1 KLRC1 KLRC2 XCL1 XCL2 KIR2DL4".split(),
    "cd8": "CD8A CD8B CD3D CD3E CD3G".split(),
    "mhc": MHC,
    "ptprc": ["PTPRC"],
    "old_nk": "NCR1 KLRD1 KLRB1 GNLY NKG7 FCGR3A XCL1 XCL2 PRF1".split(),
    "old_ctl": "CD8A CD8B GZMB PRF1 IFNG CXCL9 CXCL10 STAT1 IRF1 NKG7".split(),
}
SOURCE_TABLES = [
    (
        "Gide_2019/Gide_mmc2.xlsx",
        "https://ars.els-cdn.com/content/image/1-s2.0-S1535610819300376-mmc2.xlsx",
        "6153cd8606c17a43f2a1dd36967a5680b42693007f428daffc4bb80feefe2c15",
    ),
    (
        "Riaz_2017_GSE91061/Riaz_mmc1.xlsx",
        "https://ars.els-cdn.com/content/image/1-s2.0-S0092867417311224-mmc1.xlsx",
        "400ed0c2ef7b25763e68c4e2ff141e7c1e88eee703fe42e5cc3bca5c57b87fda",
    ),
    (
        "Riaz_2017_GSE91061/Riaz_mmc2.xlsx",
        "https://ars.els-cdn.com/content/image/1-s2.0-S0092867417311224-mmc2.xlsx",
        "0d84ca0a83c98b0dc1a56528eab0ff74c22e6f0851a470fe28788c6141f59619",
    ),
    (
        "Riaz_2017_GSE91061/Riaz_mmc3.xlsx",
        "https://ars.els-cdn.com/content/image/1-s2.0-S0092867417311224-mmc3.xlsx",
        "d4354f7a27f64bfc0fa0ba98a4f2056de2b4efa33edcf0be0e78919d8b26b82e",
    ),
]


def clinical_sources():
    import hashlib
    import requests

    for filename, url, digest in SOURCE_TABLES:
        path = raw / filename
        if not path.exists():
            response = requests.get(url, timeout=60)
            response.raise_for_status()
            if hashlib.sha256(response.content).hexdigest() != digest:
                raise ValueError(f"Publisher attachment changed: {filename}")
            path.write_bytes(response.content)
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, filename


def std(x):
    return (x - x.mean()) / x.std()


def clinical():
    rows = []
    qc = []
    coverage = []
    for p in sorted(proc.glob("*/clinical.csv")):
        c = p.parent.name
        clin = pd.read_csv(p).set_index("sample_id")
        all_n = len(clin)
        clin = clin[
            (clin.timepoint.str.upper() == "PRE")
            & ~clin.drug.str.contains("plus|EVEROLIMUS", case=False)
        ].copy()
        if c == "Gide_2019":
            s = pd.read_excel(raw / c / "Gide_mmc2.xlsx", skiprows=2).dropna(
                subset=["Patient no."]
            )
            s.index = "PD1_" + s["Patient no."].astype(int).astype(str) + "_PRE"
            s = s.loc[clin.index]
            assert s["RNA Sequencing"].str.contains("PRE", case=False).all()
            clin["recist"] = s["Best RECIST response"].str.strip()
            clin["os_time_days"] = pd.to_numeric(s["Overall Survival (Days)"])
            status = s["Last Followup Status"].str.lower().str.strip()
            assert status.str.startswith(("alive", "dead")).all()
            clin["os_event"] = status.str.startswith("dead").astype(int)
        if c == "Riaz_2017":
            s = pd.read_excel(
                raw / "Riaz_2017_GSE91061/Riaz_mmc2.xlsx", skiprows=2
            ).set_index("Patient")
            clin["os_time_days"] = clin.patient_id.map(s["Time to Death\n(weeks)"]) * 7
            clin["os_event"] = pd.to_numeric(
                clin.patient_id.map(s["Dead/Alive\n(Dead = True)"]), errors="coerce"
            )
            clin["recist"] = clin.patient_id.map(s.Response)
        if c == "Hugo_2016":
            # Original biopsy headers identify Pt16.OnTx. Paired lesions Pt27A/B share a patient.
            clin = clin.drop(index="Pt16")
            clin.loc[["Pt27A", "Pt27B"], "patient_id"] = "Pt27"
        resp = clin.recist.astype(str).str.upper().str.strip()
        clin["response_bin"] = resp.map(
            dict(
                CR=1,
                PR=1,
                PRCR=1,
                CRPR=1,
                SD=0,
                PD=0,
                **{
                    "PARTIAL RESPONSE": 1,
                    "COMPLETE RESPONSE": 1,
                    "PROGRESSIVE DISEASE": 0,
                    "STABLE DISEASE": 0,
                },
            )
        )
        expr = pd.read_parquet(p.parent / "expr_log2.parquet").reindex(
            columns=clin.index
        )
        assert not expr.isna().all().any()
        expr = expr.T.groupby(clin.patient_id).mean().T
        for _, g in clin.groupby("patient_id"):
            assert all(
                g[x].dropna().nunique() <= 1
                for x in ["response_bin", "os_event", "os_time_days"]
            )
        clin = clin.groupby("patient_id").first()
        expr = expr.sub(expr.mean(axis=1), axis=0).div(
            expr.std(axis=1).replace(0, np.nan), axis=0
        )
        for key, genes in SIG.items():
            present = expr.index.intersection(genes)
            present = present[expr.loc[present].notna().any(axis=1)]
            coverage.append(
                dict(cohort=c, feature=key, n=len(present), genes="|".join(present))
            )
            clin[key] = std(expr.loc[present].mean(axis=0))
        clin["ratio"] = clin.nk - clin.cd8
        X = sm.add_constant(clin[["ptprc", "cd8"]])
        clin["resid"] = std(sm.OLS(clin.mhc, X, missing="drop").fit().resid)
        clin["third"] = pd.qcut(clin.resid, 3, labels=["low", "middle", "high"])
        qc.append(
            dict(
                cohort=c,
                all_samples=all_n,
                baseline_patients=len(clin),
                os=clin[["os_time_days", "os_event"]].dropna().shape[0],
                events=clin.os_event.sum(),
                orr=clin.response_bin.count(),
                responses=clin.response_bin.sum(),
                old_corr=clin.old_nk.corr(clin.old_ctl),
                new_corr=clin.nk.corr(clin.cd8),
                resid_cd45=clin.resid.corr(clin.ptprc),
                ratio_cd45=clin.ratio.corr(clin.ptprc),
            )
        )
        rows.append(clin.reset_index())
    save(qc, "m4_cohorts.csv")
    save(coverage, "m4_coverage.csv")
    return pd.concat(rows, ignore_index=True)


def genomics():
    # DNA exposure: truncating/splice-site mutation or assayed homozygous deletion of any of the four genes.
    # Absence of an alteration is called only inside the sequenced population.
    out = []
    lof = "Nonsense_Mutation|Frame_Shift|Splice_Site|Nonstop_Mutation|Translation_Start_Site|stop_gained|frameshift|splice_acceptor|splice_donor|start_lost"
    p = next((raw / "Liu_2019").glob("*MOESM2*"))
    mut = pd.read_excel(
        p,
        sheet_name="All mutations",
        skiprows=5,
        usecols=["Patient", "Hugo_Symbol", "Variant_Classification"],
    )
    pos = set(
        mut.loc[
            mut.Hugo_Symbol.isin(MHC)
            & mut.Variant_Classification.str.contains(lof, na=False, case=False),
            "Patient",
        ]
    )
    wb = load_workbook(p, read_only=True)
    sheet = wb["Gene CNAs"]
    calls = {}
    for i, r in enumerate(sheet.values):
        if i == 4:
            ids = r[1:]
        if r[0] in MHC:
            calls[r[0]] = dict(zip(ids, r[1:]))
        if len(calls) == 4:
            break
    wb.close()
    cn = pd.DataFrame(calls)
    assert len(calls) == 4
    for patient in set(mut.Patient) & set(cn.dropna().index):
        out.append(
            (
                "Liu_2019",
                patient,
                int(patient in pos or cn.loc[patient].eq("HDEL").any()),
            )
        )
    p = next((raw / "Braun_2020").glob("*.xlsx"))
    ref = pd.read_excel(p, skiprows=1, usecols=["SUBJID", "MAF_Tumor_ID"]).dropna()
    mut = pd.read_excel(
        p,
        sheet_name="S2_WES_Data",
        skiprows=1,
        usecols=["Tumor_Sample_Barcode", "Hugo_Symbol", "Variant_Classification"],
    )
    pos = set(
        mut.loc[
            mut.Hugo_Symbol.isin(MHC)
            & mut.Variant_Classification.str.contains(lof, case=False, na=False),
            "Tumor_Sample_Barcode",
        ]
    )
    for patient, barcode in ref[["SUBJID", "MAF_Tumor_ID"]].itertuples(
        index=False, name=None
    ):
        if barcode in set(mut.Tumor_Sample_Barcode):
            out.append(("Braun_2020", patient, int(barcode in pos)))
    riz = raw / "Riaz_2017_GSE91061"
    ref = pd.read_excel(riz / "Riaz_mmc1.xlsx", skiprows=3)
    mut = pd.read_excel(riz / "Riaz_mmc3.xlsx", skiprows=3)
    pos = set(
        mut.loc[
            mut["Hugo Symbol"].isin(MHC)
            & mut["Variant Classification"].str.contains(lof, case=False, na=False),
            "Patient",
        ]
    )
    for patient in ref.loc[ref.Type.eq("pre"), "Patient"].dropna().unique():
        out.append(("Riaz_2017", patient, int(patient in pos)))
    rd = importlib.import_module("03_clean_layer3_clinical_icb")
    with tarfile.open(next((raw / "IMvigor210").glob("*.gz"))) as f:
        obj = rd.pairlist_to_dict(
            rdata.parser.parse_data(
                f.extractfile("IMvigor210CoreBiologies/data/fmone.RData").read()
            ).object
        )["fmone"]
    slots = rd.pairlist_to_dict(obj.attributes)
    features = rdata.conversion.convert(
        rd.pairlist_to_dict(slots["featureData"].attributes)["data"]
    )
    assert not set(MHC) & set(features.index)
    return pd.DataFrame(out, columns=["cohort", "patient_id", "loss"]).drop_duplicates()


def fit(dat, kind, var, group):
    columns = ["cohort", "ratio", "cd8", var] + (
        ["os_time_days", "os_event"] if kind == "OS" else ["response_bin"]
    )
    d = dat[columns].dropna().copy()
    if kind == "OS":
        d = d[d.os_time_days > 0]
    primary = group == "all"
    terms = ["ratio", "cd8"] + ([var, "interaction"] if primary else [])
    if primary:
        d["interaction"] = d[var] * d.ratio
    ix = "interaction" if primary else "ratio"
    results = []
    if primary and var == "loss" and d.loss.nunique() < 2:
        return [
            dict(
                model=kind,
                exposure=var,
                group=group,
                n=len(d),
                status="no genetic contrast",
            )
        ]
    with warnings.catch_warnings(record=True) as ww:
        warnings.simplefilter("always")
        try:
            if kind == "OS":
                fit = CoxPHFitter().fit(
                    d[["os_time_days", "os_event", "cohort"] + terms],
                    "os_time_days",
                    "os_event",
                    strata=["cohort"],
                )
                params, se, p = fit.params_, fit.standard_errors_, fit.summary.p
            else:
                fit = smf.glm(
                    "response_bin ~ "
                    + " + ".join(terms)
                    + (" + C(cohort)" if d.cohort.nunique() > 1 else ""),
                    data=d,
                    family=sm.families.Binomial(),
                ).fit()
                params, se, p = fit.params, fit.bse, fit.pvalues
            for term in [ix, "cd8"] if primary else [ix]:
                b = params[term]
                ss = se[term]
                unstable = ss > 5 or any(
                    issubclass(x.category, ConvergenceWarning)
                    or "separation" in str(x.message).lower()
                    for x in ww
                )
                results.append(
                    dict(
                        model=kind,
                        exposure=var,
                        group=group,
                        term=term,
                        n=len(d),
                        events=d["os_event" if kind == "OS" else "response_bin"].sum(),
                        cohorts=d.cohort.nunique(),
                        altered=d[var].sum() if var == "loss" else np.nan,
                        beta=b,
                        se=ss,
                        estimate=np.nan if unstable else np.exp(b),
                        lo=np.nan if unstable else np.exp(b - 1.96 * ss),
                        hi=np.nan if unstable else np.exp(b + 1.96 * ss),
                        p=np.nan if unstable else p[term],
                        status="unstable" if unstable else "ok",
                    )
                )
        except (ValueError, np.linalg.LinAlgError, ArithmeticError, RuntimeError) as e:
            results.append(
                dict(model=kind, exposure=var, group=group, n=len(d), status=str(e))
            )
    return results


def single():
    a = ad.read_h5ad(ROOT / "data_processed/layer2_single_cell/SKCM_GSE115978.h5ad")
    sc = importlib.import_module("07_module3_sc_patient_matching")
    x = sc.log1p_norm_matrix(a)
    a.obs["mhc"] = np.asarray(x[:, a.var_names.get_indexer(MHC)].mean(axis=1)).ravel()
    rows = []
    for patient, g in a.obs.groupby("patient_id", observed=True):
        mal = g.cell_type.eq("Mal")
        immune = g.cell_type.isin(
            ["T.CD8", "T.CD4", "T.cell", "NK", "B.cell", "Macrophage"]
        )
        nk = g.cell_type.eq("NK").sum()
        cd = g.cell_type.eq("T.CD8").sum()
        rows.append(
            dict(
                patient=patient,
                treatment="|".join(g["treatment.group"].astype(str).unique()),
                mal=mal.sum(),
                n_immune=immune.sum(),
                nk=nk,
                cd8=cd,
                mhc=g.loc[mal, "mhc"].mean() if mal.sum() >= 15 else np.nan,
                nk_frac=nk / immune.sum() if immune.any() else np.nan,
                ratio=nk / cd if cd else np.nan,
            )
        )
    d = pd.DataFrame(rows)
    q = d.dropna(subset=["mhc"])
    d["low_high"] = (
        (d.mhc <= q.mhc.quantile(1 / 3))
        & (d.ratio >= q.ratio.quantile(2 / 3))
        & (d.ratio > 0)
    )
    save(d, "m4_sc.csv")
    reg = []
    for v in ["nk_frac", "ratio"]:
        s = d[["mhc", v]].dropna()
        rr = stats.spearmanr(s.mhc, s[v])
        reg.append(dict(feature=v, n=len(s), rho=rr.statistic, p=rr.pvalue))
    save(reg, "m4_sc_correlations.csv")


if __name__ == "__main__":
    clinical_sources()
    d = clinical()
    single()
    g = genomics()
    d = d.merge(g, on=["patient_id", "cohort"], how="left", validate="one_to_one")
    save(d, "m4_patients.csv")
    rows = []
    for kind in ["OS", "ORR"]:
        for var in ["loss", "resid"]:
            rows.extend(fit(d, kind, var, "all"))
            for group in ["low", "high"]:
                ds = (
                    d[d.third.eq(group)]
                    if var == "resid"
                    else d[d.loss.eq(1 if group == "low" else 0)]
                )
                if len(ds) > 3:
                    rows.extend(fit(ds, kind, var, group))
    save(rows, "m4_models.csv")
