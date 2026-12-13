"""Freeze scores before any R4 endpoints. Input label tables are not read."""

from pathlib import Path
import hashlib, json, warnings
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from immune_audit_common import ROOT, POOL, legacy, z
from router_stats import Fold

OUT = ROOT / "results/tables/r4"
RAW = ROOT / "data_raw/r4"
R3 = OUT.parent / "r3_translational"
T1 = R3 / "t1b_deployment_gates_master.csv"
T2 = R3 / "t2_translatable_scorecard_master.csv"
QC = OUT.parent / "module1/m1_screen_qc_audit_102.csv"
MAT = ROOT / "data_processed/layer1_crispr/immune_screens_zscore_matrix.parquet"
SC = OUT.parent / "module1/m1_context_scorecard_master.csv"
TSG = OUT / "tsg.csv"
G = "Global_Immune_Avg"
R = "Standard_Kolde_RRA"
B = "Tcell_Boost_Score"
C = ["Tcell_CRISPRi_Min", "Tcell_SuppressiveTME_Mean"]
D = "malignant_detection"
O = "organoid_3d_chronos_mean"
SEAL = OUT / "ranking_seal.json"
NAMED = "TRAF2 TBK1 STUB1 BIRC2 ATG9A RIPK1 CD47 NCSTN HDAC6 GSK3B PTPN2 TNFAIP3 ATG7 VPS4B EI24 WIPI2 RB1CC1 VPS37A STK11 PTEN KEAP1 MAP3K7 TRAF6 ARID1A SETD2 CREBBP B2M JAK1 JAK2 IFNGR1 IFNGR2 APLNR CD58 CASP8".split()


def sha(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify():
    for p, h in json.loads(SEAL.read_text(encoding="utf8")).items():
        if sha(ROOT / p) != h:
            raise ValueError(p)


def score(x, modern):
    x = x.sort_index().copy()
    x["core"] = -x.tumor_robust_z
    x["Worst_Context_Z"] = x[POOL].max(axis=1)
    x["alert"] = x.Worst_Context_Z.ge(2.5)
    x["t_harm"] = x[C[0]].le(-2.5) | x[C[1]].le(-1.8)
    x["t_observed"] = x[C].notna().all(axis=1)
    x["bonus"] = 0.25 * ((x[B].fillna(0) - 1.5) / 2.5).clip(0, 1).where(
        x.is_Tcell_DualBenefit.eq(True) & ~x.t_harm, 0
    )
    x["tail"] = x.core + x.bonus
    x["expressed"] = x[D].ge(0.10)
    ok = x.expressed & x.t_observed & ~x.t_harm & ~x.alert
    if modern:
        x["pass_3d"] = x[O].gt(-0.6)
        x["TSG"] = x.index.isin(pd.read_csv(TSG).gene) | x.index.isin(
            ["STK11", "PTEN", "KEAP1"]
        )
        ok &= x.pass_3d & ~x.TSG
    x["eligible"] = ok
    x["path"] = np.select(
        [x.TSG if modern else np.zeros(len(x), bool), x.alert, x.t_harm, ok],
        ["TSG_hold", "context_review", "C_delivery_review", "A_research"],
        default="insufficient_or_gate",
    )
    methods = {"R4": "tail", "Global": G, "RRA": R, "Core": "core", "Tail": "tail"}
    if modern:
        methods["T2"] = "Bio_Only_Score"
    for method, field in methods.items():
        s = x[field] if field not in (G, R) else -x[field]
        if method == "R4":
            s = s + ok.astype(int) * (1 + s.max() - s.min())
        x[method] = s.rank(method="first", ascending=False).astype(int)
    return x


def historical():
    # Original publications by end of 2022. Historical data were later harmonized.
    q = pd.read_csv(QC)
    q = q[
        (q.qc_tier == "CORE_GENOMEWIDE")
        & (q.perturbation_side == "Cancer_Cell")
        & q.refined_context.isin(POOL)
        & ~q.study_id.str.contains("Feng_2024")
    ].copy()
    assert q.study_id.nunique() == 17
    q["model"] = q.cell_line.map(legacy.canonical_model_key)
    q[["study_id", "pmid", "screen_id", "refined_context", "model"]].to_csv(
        OUT / "training_2022.csv", index=False
    )
    dm = pd.read_csv(RAW / "DepMap22Q4.csv", index_col=0)
    dm.columns = dm.columns.str.split(" (", regex=False).str[0].str.strip().str.upper()
    med = dm.T.groupby(level=0).median().median(axis=1)
    raw = pd.read_parquet(MAT, columns=list(q.screen_id))
    arms = []
    cols = {}
    for i, ((c, s, m), g) in enumerate(
        q.groupby(["refined_context", "study_id", "model"])
    ):
        arms.append(dict(context=c, study=s, model=m, block=s + "|" + m))
        cols[i] = legacy.resid_intrinsic(z(raw[g.screen_id].mean(axis=1)), z(med))[0]
    mat = pd.DataFrame(cols)
    genes = mat.index.intersection(med[med > -0.6].index)
    f = Fold(
        pd.DataFrame(arms), mat.to_numpy().T, mat.index.get_indexer(genes), POOL[0]
    )
    pred = f.fit(f.full, score=True)[2]
    x = pd.DataFrame(
        {c: f.context(c, f.context_mask[c])[0][f.eligible] for c in f.contexts},
        index=genes,
    )
    x.index.name = "gene"
    x = x[x.notna().sum(axis=1) >= 2].copy()
    x["tumor_robust_z"] = x.mean(axis=1)
    x[G] = pd.Series(pred[G], index=genes)
    x[R] = legacy.kolde_rra_score(mat)
    x = x.dropna(subset=[G, R])
    t = pd.read_csv(SC, index_col="gene")
    x = x.join(t[[B, "is_Tcell_DualBenefit", *C]])
    # Re-read the two historical single-cell datasets, not modern T2-filtered genes.
    from importlib import import_module

    expr = import_module("22_t2_translatable_target_discovery").expression_summary()
    return score(x.join(expr[[D]]), False)


def main():
    if SEAL.exists():
        verify()
        return
    current = score(pd.read_csv(T2, index_col="gene"), True)
    assert (
        current.eligible.sum() >= 100
        and current.loc[current.R4.le(100), "eligible"].all()
    )
    current.sort_values("R4").to_csv(OUT / "discover.csv")
    hist = historical()
    hist.sort_values("R4").to_csv(OUT / "historical.csv")
    paths = [
        T1,
        T2,
        TSG,
        SC,
        QC,
        MAT,
        RAW / "DepMap22Q4.csv",
        ROOT / "docs/R4_分析方案.md",
        Path(__file__).resolve(),
        OUT / "discover.csv",
        OUT / "historical.csv",
        OUT / "training_2022.csv",
    ]
    data = {f.relative_to(ROOT).as_posix(): sha(f) for f in paths}
    with SEAL.open("x", encoding="utf8") as h:
        json.dump(data, h, ensure_ascii=False, indent=2)
    print("SEALED", sha(SEAL))


if __name__ == "__main__":
    warnings.filterwarnings("ignore", message="Mean of empty slice")
    with threadpool_limits(limits=1):
        main()
