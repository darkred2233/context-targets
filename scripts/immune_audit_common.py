from pathlib import Path
import importlib
import numpy as np
import pandas as pd

legacy = importlib.import_module("06_module2_switches_and_benchmark")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/tables/december_audit"
OUT.mkdir(parents=True, exist_ok=True)
FIVE = [
    "CAR-T_Coculture",
    "CTL_Coculture",
    "Cytokine_IFNg",
    "Cytokine_TNFa",
    "InVivo_ICB",
]
POOL = FIVE[:4] + ["NK_Coculture", "InVivo_WT_Immune"]


def z(s):
    return legacy.robust_zscore(s).clip(-15, 15)


def load_data(baseline=False):
    matrix = pd.read_parquet(
        ROOT / "data_processed/layer1_crispr/immune_screens_zscore_matrix.parquet"
    )
    meta = pd.read_csv(ROOT / "results/tables/module1/m1_screen_qc_audit_102.csv")
    meta = meta[
        meta.perturbation_side.eq("Cancer_Cell")
        & meta.qc_tier.isin(["CORE_GENOMEWIDE", "MECHANISTIC_NKDEP_PANEL"])
    ].copy()
    if baseline == "uniform_qc":
        meta = meta[
            (meta.qc_tier != "CORE_GENOMEWIDE")
            | (meta.n_genes.ge(15000) & meta.frac_neg.between(0.40, 0.60))
        ]
    elif baseline:
        meta = meta[~meta.screen_id.str.startswith("ICRAFT_")]
    meta["model_key"] = meta.cell_line.map(legacy.canonical_model_key)
    dm = pd.read_csv(
        ROOT / "data_raw/crispr_depmap/CRISPRGeneEffect_26Q3.csv", index_col=0
    )
    dm.columns = dm.columns.str.split(" (", regex=False).str[0].str.strip().str.upper()
    med = dm.T.groupby(level=0).median().median(axis=1)
    return matrix[meta.screen_id], meta, med, z(med)


def save(rows, file):
    pd.DataFrame(rows).to_csv(OUT / file, index=False)
