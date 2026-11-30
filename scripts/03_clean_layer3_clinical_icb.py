r"""
Layer 3 Cleaning Pipeline: 6 Clinical ICB Immunotherapy Cohorts
Reads raw clinical + RNA-seq data from data_raw\clinical_icb\
and outputs harmonized per-cohort pairs in data_processed\layer3_clinical_icb\:
  {cohort}/
    - expr_log2.parquet    (genes x sample_id, float32, uppercase official gene symbols, log2 scale)
    - clinical.csv         (uniform schema: cohort, sample_id, patient_id, cancer_type, drug, timepoint,
                            recist, response_bin, os_time_days, os_event, pfs_time_days, pfs_event,
                            immune_phenotype, extra_notes)
  Plus master summary:
    - all_cohorts_clinical_master.csv
    - cohort_qc_summary.csv
"""
import gzip
import io
import re
import tarfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import rdata

ROOT = Path(__file__).resolve().parent.parent
RAW_ICB = ROOT / "data_raw" / "clinical_icb"
OUT_ICB = ROOT / "data_processed" / "layer3_clinical_icb"
OUT_ICB.mkdir(parents=True, exist_ok=True)


def sym_name(obj):
    while obj is not None and getattr(obj, "referenced_object", None) is not None:
        obj = obj.referenced_object
    if obj is None:
        return None
    v = getattr(obj, "value", None)
    if v is not None and hasattr(v, "value"):
        return v.value.decode("utf-8", "replace") if isinstance(v.value, bytes) else str(v.value)
    return str(v)


def pairlist_to_dict(pl):
    out = {}
    cur = pl
    while cur is not None and getattr(cur, "value", None) is not None:
        if isinstance(cur.value, tuple) and len(cur.value) == 2:
            tname = sym_name(getattr(cur, "tag", None))
            out[tname] = cur.value[0]
            cur = cur.value[1]
        else:
            break
    return out


def env_to_dict(env_obj):
    res = {}
    if env_obj is None or getattr(env_obj, "value", None) is None:
        return res
    fr = getattr(env_obj.value, "frame", None)
    if fr is not None:
        res.update(pairlist_to_dict(fr))
    ht = getattr(env_obj.value, "hash_table", None)
    if ht is not None and getattr(ht, "value", None) is not None:
        for bucket in ht.value:
            if bucket is not None and getattr(bucket, "value", None) is not None:
                res.update(pairlist_to_dict(bucket))
    return res


def standardize_expr(df: pd.DataFrame, already_log2: bool = False) -> pd.DataFrame:
    """Clean gene index (uppercase, deduplicate by mean), ensure numeric float32, log2(x+1) if linear."""
    df = df.copy()
    df.index = df.index.astype(str).str.strip().str.upper()
    df = df[~df.index.isin(["", "NAN", "NONE", "NA", "-"])]
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.dropna(how="all")
    if df.index.duplicated().any():
        df = df.groupby(df.index).mean()
    arr = df.values.astype(np.float32)
    if not already_log2:
        arr = np.log2(np.clip(arr, 0.0, None) + 1.0).astype(np.float32)
    return pd.DataFrame(arr, index=df.index, columns=[str(c).strip() for c in df.columns])


def map_recist_binary(val) -> float:
    s = str(val).strip().upper()
    if s in {"CR", "PR", "CR/PR", "PR/CR", "CRPR", "PRCR", "COMPLETE RESPONSE", "PARTIAL RESPONSE", "RESPONDER", "R", "CB"}:
        return 1.0
    if s in {"SD", "PD", "SD/PD", "STABLE DISEASE", "PROGRESSIVE DISEASE", "NON-RESPONDER", "NR", "NCB"}:
        return 0.0
    return np.nan


def save_cohort(name: str, expr: pd.DataFrame, clin: pd.DataFrame):
    cdir = OUT_ICB / name
    cdir.mkdir(parents=True, exist_ok=True)
    # Align sample_id
    clin = clin.copy()
    clin["sample_id"] = clin["sample_id"].astype(str).str.strip()
    common = [s for s in clin["sample_id"] if s in expr.columns]
    expr_aligned = expr[common]
    clin_aligned = clin[clin["sample_id"].isin(common)].drop_duplicates(subset=["sample_id"]).copy()
    # Reorder clin to match expr columns
    clin_aligned = clin_aligned.set_index("sample_id").loc[common].reset_index()

    expr_aligned.to_parquet(cdir / "expr_log2.parquet")
    clin_aligned.to_csv(cdir / "clinical.csv", index=False, encoding="utf-8-sig")
    n_resp = int((clin_aligned["response_bin"] == 1).sum())
    n_nonresp = int((clin_aligned["response_bin"] == 0).sum())
    n_os = int(clin_aligned["os_time_days"].notna().sum())
    print(f"  [OK] {name:<18} | expr={expr_aligned.shape[0]:,} genes x {expr_aligned.shape[1]} samples | R={n_resp}, NR={n_nonresp}, OS={n_os}")
    return clin_aligned


def clean_imvigor210():
    print("\n[1/6] Cleaning IMvigor210 (Urothelial anti-PD-L1, Genentech official 1.0.1)...")
    p = RAW_ICB / "IMvigor210" / "IMvigor210CoreBiologies_1.0.1.tar.gz"
    with tarfile.open(p, "r:gz") as tf:
        raw = tf.extractfile("IMvigor210CoreBiologies/data/cds.RData").read()
    parsed = rdata.parser.parse_data(raw)
    top = pairlist_to_dict(parsed.object)
    slots = pairlist_to_dict(top["cds"].attributes)
    pheno_df = rdata.conversion.convert(pairlist_to_dict(slots["phenoData"].attributes)["data"])
    feat_df = rdata.conversion.convert(pairlist_to_dict(slots["featureData"].attributes)["data"])
    ad_dict = env_to_dict(slots["assayData"])
    counts_obj = rdata.conversion.convert(ad_dict["counts"])
    # counts_obj may be xarray.DataArray or numpy ndarray
    counts = np.asarray(counts_obj, dtype=np.float64)

    # Convert counts to TPM using gene lengths from featureData
    lengths = pd.to_numeric(feat_df["length"], errors="coerce").fillna(1000.0).values
    lengths = np.where(lengths <= 0, 1000.0, lengths) / 1000.0  # kb
    rpk = counts / lengths[:, None]
    scale = rpk.sum(axis=0, keepdims=True) / 1e6
    scale = np.where(scale <= 0, 1.0, scale)
    tpm = rpk / scale

    gene_sym = feat_df["symbol"].fillna(feat_df["Symbol"]).astype(str)
    sample_ids = [str(x) for x in pheno_df.index]
    expr_raw = pd.DataFrame(tpm, index=gene_sym.values, columns=sample_ids)
    expr = standardize_expr(expr_raw, already_log2=False)

    # Build entrez -> symbol map for downstream Riaz 2017 mapping
    entrez_map = dict(zip(
        feat_df["entrez_id"].astype(str).str.replace(r"\.0$", "", regex=True),
        gene_sym.astype(str).str.strip().str.upper(),
    ))

    # Map clinical columns
    pcols = {str(c): c for c in pheno_df.columns}
    os_col = pcols.get("os", None)
    ev_col = pcols.get("censOS", None)
    resp_col = pcols.get("Best Confirmed Overall Response", None)
    imm_col = pcols.get("Immune phenotype", None)

    recist = pheno_df[resp_col].astype(str) if resp_col else pd.Series("NA", index=pheno_df.index)
    # IMvigor210 os is in months -> convert to days (* 30.4375)
    os_days = pd.to_numeric(pheno_df[os_col], errors="coerce") * 30.4375 if os_col else np.nan
    os_ev = pd.to_numeric(pheno_df[ev_col], errors="coerce") if ev_col else np.nan

    clin = pd.DataFrame({
        "cohort": "IMvigor210",
        "sample_id": sample_ids,
        "patient_id": sample_ids,
        "cancer_type": "Urothelial",
        "drug": "Atezolizumab_antiPDL1",
        "timepoint": "Pre",
        "recist": recist.values,
        "response_bin": [map_recist_binary(x) for x in recist],
        "os_time_days": os_days.values if hasattr(os_days, "values") else os_days,
        "os_event": os_ev.values if hasattr(os_ev, "values") else os_ev,
        "pfs_time_days": np.nan,
        "pfs_event": np.nan,
        "immune_phenotype": pheno_df[imm_col].astype(str).values if imm_col else "NA",
    })
    return save_cohort("IMvigor210", expr, clin), entrez_map


def clean_braun_2020():
    print("\n[2/6] Cleaning Braun 2020 (ccRCC CheckMate anti-PD-1 vs Everolimus, Nat Med)...")
    p = RAW_ICB / "Braun_2020" / "Braun_2020_NatMed_TableS1_S4_MOESM2.xlsx"
    clin_raw = pd.read_excel(p, sheet_name="S1_Clinical_and_Immune_Data", skiprows=1)
    expr_raw = pd.read_excel(p, sheet_name="S4A_RNA_Expression", skiprows=1)

    gcol = expr_raw.columns[0]
    expr_raw = expr_raw.set_index(gcol)
    # Braun S4A values are already log2-normalized (median ~20-25 or log2 upper quartile; check max)
    vmax = np.nanpercentile(pd.to_numeric(expr_raw.iloc[:100, 0], errors="coerce"), 95)
    already_log2 = bool(vmax < 50)
    expr = standardize_expr(expr_raw, already_log2=already_log2)

    sub = clin_raw.dropna(subset=["RNA_ID"]).copy()
    sub = sub[sub["RNA_ID"].astype(str).str.strip().ne("NA")]
    # PFS and OS in Braun 2020 are in months; OS_CNSR: 1=event (death) or 0=censored (verify convention: CNSR in Braun CheckMate is 1=event, 0=censored)
    clin = pd.DataFrame({
        "cohort": "Braun_2020",
        "sample_id": sub["RNA_ID"].astype(str).str.strip().values,
        "patient_id": sub["SUBJID"].astype(str).str.strip().values,
        "cancer_type": "ccRCC",
        "drug": sub["Arm"].astype(str).str.strip().values,
        "timepoint": "Pre",
        "recist": sub["ORR"].astype(str).values,
        "response_bin": [map_recist_binary(x) for x in sub["ORR"]],
        "os_time_days": pd.to_numeric(sub["OS"], errors="coerce").values * 30.4375,
        "os_event": pd.to_numeric(sub["OS_CNSR"], errors="coerce").values,
        "pfs_time_days": pd.to_numeric(sub["PFS"], errors="coerce").values * 30.4375,
        "pfs_event": pd.to_numeric(sub["PFS_CNSR"], errors="coerce").values,
        "immune_phenotype": sub["ImmunoPhenotype"].astype(str).values,
        "del_9p21_3": sub["Deletion_9p21.3"].values if "Deletion_9p21.3" in sub.columns else np.nan,
    })
    return save_cohort("Braun_2020", expr, clin)


def clean_liu_2019():
    print("\n[3/6] Cleaning Liu 2019 (Melanoma anti-PD-1, Nat Med)...")
    cpath = RAW_ICB / "Liu_2019" / "Liu_2019_NatMed_Clinical_MOESM4.xlsx"
    epath = RAW_ICB / "Liu_2019" / "Liu_2019_NatMed_TPM_MOESM3.txt"

    clin_raw = pd.read_excel(cpath, sheet_name="Supplemental Table 1", skiprows=2)
    pid_col = clin_raw.columns[0]
    clin_raw = clin_raw.dropna(subset=[pid_col]).copy()
    clin_raw["patient_id"] = clin_raw[pid_col].astype(str).str.strip()

    tpm = pd.read_csv(epath, sep="\t", index_col=0)
    # In Liu MOESM3, rows are patients (Patient1, ...) and columns are genes! Transpose if needed
    if tpm.shape[0] < tpm.shape[1]:
        tpm = tpm.T
    expr = standardize_expr(tpm, already_log2=False)

    clin = pd.DataFrame({
        "cohort": "Liu_2019",
        "sample_id": clin_raw["patient_id"].values,
        "patient_id": clin_raw["patient_id"].values,
        "cancer_type": "Melanoma",
        "drug": clin_raw["Tx"].astype(str).values if "Tx" in clin_raw.columns else "AntiPD1",
        "timepoint": "Pre",
        "recist": clin_raw["BR"].astype(str).values,
        "response_bin": [map_recist_binary(x) for x in clin_raw["BR"]],
        "os_time_days": pd.to_numeric(clin_raw["OS"], errors="coerce").values,
        "os_event": pd.to_numeric(clin_raw["dead"], errors="coerce").values,
        "pfs_time_days": pd.to_numeric(clin_raw["PFS"], errors="coerce").values,
        "pfs_event": pd.to_numeric(clin_raw["progressed"], errors="coerce").values,
        "immune_phenotype": "NA",
    })
    return save_cohort("Liu_2019", expr, clin)


def parse_geo_series_matrix(gz_path: Path) -> pd.DataFrame:
    rows = {}
    chars = []
    with gzip.open(gz_path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title\t"):
                rows["title"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession\t"):
                rows["gsm"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                chars.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
    n = len(rows["title"])
    parsed_chars = [{} for _ in range(n)]
    for ch_row in chars:
        for i, val in enumerate(ch_row[:n]):
            if ":" in val:
                k, v = val.split(":", 1)
                parsed_chars[i][k.strip().lower()] = v.strip()
    df = pd.DataFrame(parsed_chars)
    df["title"] = rows["title"]
    df["gsm"] = rows["gsm"]
    return df


def clean_riaz_2017(entrez_map: dict):
    print("\n[4/6] Cleaning Riaz 2017 (Melanoma anti-PD-1, GSE91061)...")
    fpkm = pd.read_csv(RAW_ICB / "Riaz_2017_GSE91061" / "GSE91061_fpkm.csv.gz", index_col=0)
    # Map Entrez IDs to official gene symbols
    entrez_ids = fpkm.index.astype(str).str.replace(r"\.0$", "", regex=True)
    mapped = entrez_ids.map(entrez_map)
    fpkm = fpkm[mapped.notna()].copy()
    fpkm.index = mapped[mapped.notna()].values
    expr = standardize_expr(fpkm, already_log2=False)

    geo = parse_geo_series_matrix(RAW_ICB / "Riaz_2017_GSE91061" / "GSE91061_series_matrix.txt.gz")
    resp = geo.get("response", pd.Series("NA", index=geo.index))
    visit = geo.get("visit (pre or on treatment)", pd.Series("NA", index=geo.index))
    pids = [t.split("_")[0] for t in geo["title"]]

    clin = pd.DataFrame({
        "cohort": "Riaz_2017",
        "sample_id": geo["title"].values,
        "patient_id": pids,
        "cancer_type": "Melanoma",
        "drug": "Nivolumab_antiPD1",
        "timepoint": visit.values,
        "recist": resp.values,
        "response_bin": [map_recist_binary(x) for x in resp],
        "os_time_days": np.nan,
        "os_event": np.nan,
        "pfs_time_days": np.nan,
        "pfs_event": np.nan,
        "immune_phenotype": "NA",
    })
    return save_cohort("Riaz_2017", expr, clin)


def clean_hugo_2016():
    print("\n[5/6] Cleaning Hugo 2016 (Melanoma anti-PD-1, GSE78220)...")
    fpkm = pd.read_excel(RAW_ICB / "Hugo_2016_GSE78220" / "GSE78220_PatientFPKM.xlsx", sheet_name="FPKM")
    fpkm = fpkm.set_index(fpkm.columns[0])
    # Rename columns like Pt1.baseline -> Pt1 to match GEO titles
    col_map = {c: str(c).split(".")[0] for c in fpkm.columns}
    fpkm = fpkm.rename(columns=col_map)
    expr = standardize_expr(fpkm, already_log2=False)

    geo = parse_geo_series_matrix(RAW_ICB / "Hugo_2016_GSE78220" / "GSE78220_series_matrix.txt.gz")
    resp = geo.get("anti-pd-1 response", pd.Series("NA", index=geo.index))
    os_days = pd.to_numeric(geo.get("overall survival (days)", pd.Series(np.nan, index=geo.index)), errors="coerce")
    vital = geo.get("vital status", pd.Series("NA", index=geo.index)).astype(str).str.lower()
    os_ev = vital.map(lambda v: 1.0 if "dead" in v else (0.0 if "alive" in v else np.nan))

    clin = pd.DataFrame({
        "cohort": "Hugo_2016",
        "sample_id": geo["title"].values,
        "patient_id": geo["title"].values,
        "cancer_type": "Melanoma",
        "drug": "Pembrolizumab_antiPD1",
        "timepoint": "Pre",
        "recist": resp.values,
        "response_bin": [map_recist_binary(x) for x in resp],
        "os_time_days": os_days.values,
        "os_event": os_ev.values,
        "pfs_time_days": np.nan,
        "pfs_event": np.nan,
        "immune_phenotype": "NA",
    })
    return save_cohort("Hugo_2016", expr, clin)


def clean_gide_2019():
    print("\n[6/6] Cleaning Gide 2019 (Melanoma anti-PD-1 / anti-CTLA-4, Cancer Cell)...")
    zp = RAW_ICB / "Gide_2019" / "Gide_Quek_CancerCell2019_master.zip"
    with zipfile.ZipFile(zp) as z:
        df = pd.read_csv(io.BytesIO(z.read("Gide_Quek_CancerCell2019-master/cancercell_normalized_counts_genenames.txt")), sep="\t")
    sample_cols = [c for c in df.columns if c not in {"ID", "Gene", "Description"}]
    expr_raw = df.set_index("Gene")[sample_cols]
    expr = standardize_expr(expr_raw, already_log2=False)

    # Parse treatment arm & timepoint from official sample names (e.g., PD1_10_PRE, ipiPD1_19_EDT)
    rows = []
    for s in expr.columns:
        parts = s.split("_")
        arm = "Nivolumab_or_Pembrolizumab_antiPD1" if parts[0].upper() == "PD1" else "Ipilimumab_plus_antiPD1"
        tp = parts[2] if len(parts) >= 3 else "NA"
        pid = f"{parts[0]}_{parts[1]}" if len(parts) >= 2 else s
        rows.append({
            "cohort": "Gide_2019",
            "sample_id": s,
            "patient_id": pid,
            "cancer_type": "Melanoma",
            "drug": arm,
            "timepoint": tp,
            "recist": "Pending_TableS1",
            "response_bin": np.nan,
            "os_time_days": np.nan,
            "os_event": np.nan,
            "pfs_time_days": np.nan,
            "pfs_event": np.nan,
            "immune_phenotype": "NA",
        })
    clin = pd.DataFrame(rows)
    return save_cohort("Gide_2019", expr, clin)


def main():
    all_clin = []
    c_imv, entrez_map = clean_imvigor210()
    all_clin.append(c_imv)
    all_clin.append(clean_braun_2020())
    all_clin.append(clean_liu_2019())
    all_clin.append(clean_riaz_2017(entrez_map))
    all_clin.append(clean_hugo_2016())
    all_clin.append(clean_gide_2019())

    master = pd.concat(all_clin, ignore_index=True)
    master.to_csv(OUT_ICB / "all_cohorts_clinical_master.csv", index=False, encoding="utf-8-sig")

    qc = master.groupby(["cohort", "cancer_type"], as_index=False).agg(
        n_samples=("sample_id", "count"),
        n_patients=("patient_id", "nunique"),
        n_responders=("response_bin", lambda s: int((s == 1).sum())),
        n_nonresponders=("response_bin", lambda s: int((s == 0).sum())),
        n_with_os=("os_time_days", lambda s: int(s.notna().sum())),
        n_with_pfs=("pfs_time_days", lambda s: int(s.notna().sum())),
    )
    qc.to_csv(OUT_ICB / "cohort_qc_summary.csv", index=False, encoding="utf-8-sig")
    print("\n" + "=" * 72)
    print(f"LAYER 3 CLEANING COMPLETE: {len(master)} total RNA-seq samples across 6 ICB cohorts")
    print("=" * 72)
    print(qc.to_string(index=False))


if __name__ == "__main__":
    main()
