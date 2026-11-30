r"""
Layer 2 (Single-Cell) & Layer 4 (Drug Translation) Cleaning Pipeline.

Outputs:
  Layer 2 -> data_processed\layer2_single_cell\
    - SKCM_GSE115978.h5ad                  (Jerby-Arnon 2018 melanoma ICB, sparse AnnData)
    - SKCM_GSE120575.h5ad                  (Sade-Feldman 2018 melanoma ICB + TISCH2 cell types & Response, sparse AnnData)
    - CRC_GSE132465_cell_meta.parquet      (Lee 2020 CRC 63k cells metadata)
    - pan_cancer_patient_tme_summary.csv   (Patient-level Malignant & CD8+ T / immune infiltration summary across all 3 cohorts)

  Layer 4 -> data_processed\layer4_drugs\
    - gene_druggability_master.csv         (Full-genome gene -> drugs, approved status, interaction types, druggability categories)
    - dgidb_interactions_clean.parquet     (Clean gene-drug interaction edge table)
"""
import gzip
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parent.parent
RAW_SC = ROOT / "data_raw" / "single_cell"
RAW_DRUG = ROOT / "data_raw" / "drug_perturbation"
OUT_SC = ROOT / "data_processed" / "layer2_single_cell"
OUT_DRUG = ROOT / "data_processed" / "layer4_drugs"
OUT_SC.mkdir(parents=True, exist_ok=True)
OUT_DRUG.mkdir(parents=True, exist_ok=True)


def clean_layer4_drugs():
    print("\n=== CLEANING LAYER 4: DRUGGABILITY & DRUG-GENE INTERACTIONS ===")
    inter = pd.read_csv(RAW_DRUG / "dgidb_interactions.tsv", sep="\t", low_memory=False)
    drugs = pd.read_csv(RAW_DRUG / "dgidb_drugs.tsv", sep="\t", low_memory=False)
    cats = pd.read_csv(RAW_DRUG / "dgidb_categories.tsv", sep="\t", low_memory=False)

    print(f"  DGIdb raw: {len(inter):,} interactions, {len(drugs):,} drugs, {len(cats):,} category rows")
    # Standardize gene symbols
    gcol = "gene_name" if "gene_name" in inter.columns else inter.columns[0]
    dcol = "drug_name" if "drug_name" in inter.columns else [c for c in inter.columns if "drug" in c.lower()][0]
    inter["gene"] = inter[gcol].astype(str).str.strip().str.upper()
    inter["drug_clean"] = inter[dcol].astype(str).str.strip().str.upper()
    inter = inter[~inter["gene"].isin(["", "NAN", "NONE", "NULL"]) & ~inter["drug_clean"].isin(["", "NAN", "NONE", "NULL"])].copy()

    # Check approved flag
    app_col = [c for c in inter.columns if "approved" in c.lower()]
    if app_col:
        inter["is_approved"] = inter[app_col[0]].astype(str).str.lower().isin(["true", "1", "yes", "approved"])
    else:
        inter["is_approved"] = False

    itype_col = [c for c in inter.columns if "interaction_type" in c.lower()]
    inter["itype"] = inter[itype_col[0]].fillna("").astype(str) if itype_col else ""

    inter.to_parquet(OUT_DRUG / "dgidb_interactions_clean.parquet", index=False)

    # Aggregate per gene
    def agg_gene(g):
        all_drugs = sorted(set(g["drug_clean"]))
        app_drugs = sorted(set(g.loc[g["is_approved"], "drug_clean"]))
        itypes = sorted(set(x for x in g["itype"] if x and x != "NULL" and x != "nan"))
        return pd.Series({
            "n_dgidb_drugs": len(all_drugs),
            "n_approved_drugs": len(app_drugs),
            "approved_drugs": "; ".join(app_drugs[:15]),
            "top_drugs": "; ".join(all_drugs[:15]),
            "interaction_types": "; ".join(itypes[:10]),
        })

    gene_drug = inter.groupby("gene").apply(agg_gene, include_groups=False).reset_index()

    # Categories per gene
    cgcol = "name" if "name" in cats.columns else ("entrez_gene_symbol" if "entrez_gene_symbol" in cats.columns else cats.columns[0])
    ccol = "name-2" if "name-2" in cats.columns else ("category" if "category" in cats.columns else cats.columns[1])
    cats["gene"] = cats[cgcol].astype(str).str.strip().str.upper()
    cat_agg = (
        cats.dropna(subset=["gene", ccol])
        .groupby("gene")[ccol]
        .apply(lambda s: "; ".join(sorted(set(s.astype(str)))))
        .reset_index(name="druggable_categories")
    )

    master = pd.merge(gene_drug, cat_agg, on="gene", how="outer")
    master["n_dgidb_drugs"] = master["n_dgidb_drugs"].fillna(0).astype(int)
    master["n_approved_drugs"] = master["n_approved_drugs"].fillna(0).astype(int)
    master["is_clinically_actionable"] = master["druggable_categories"].fillna("").str.contains("CLINICALLY ACTIONABLE", case=False) | (master["n_approved_drugs"] > 0)

    # Cross-flag existing ChEMBL33 / CIViC / druggable_genes.txt
    dg_txt = set(pd.read_csv(RAW_DRUG / "druggable_genes.txt", header=None)[0].astype(str).str.strip().str.upper())
    master["in_dgidb_druggable_list"] = master["gene"].isin(dg_txt)

    out_path = OUT_DRUG / "gene_druggability_master.csv"
    master.sort_values(["n_approved_drugs", "n_dgidb_drugs", "gene"], ascending=[False, False, True]).to_csv(out_path, index=False, encoding="utf-8-sig")
    print(f"  [OK] Wrote {out_path.name}: {len(master):,} genes ({master['n_approved_drugs'].gt(0).sum():,} with approved drugs, {master['is_clinically_actionable'].sum():,} actionable)")


def clean_gse115978():
    print("\n[1/3] Cleaning SKCM_GSE115978 (Jerby-Arnon 2018 Melanoma ICB scRNA-seq)...")
    ann = pd.read_csv(RAW_SC / "SKCM_GSE115978" / "GSE115978_cell.annotations.csv.gz")
    cnt = pd.read_csv(RAW_SC / "SKCM_GSE115978" / "GSE115978_counts.csv.gz", index_col=0)
    # Align cells
    ann = ann.set_index("cells")
    common = [c for c in cnt.columns if c in ann.index]
    cnt = cnt[common]
    obs = ann.loc[common].copy()
    obs["patient_id"] = obs["samples"].astype(str)
    obs["cell_type"] = obs["cell.types"].astype(str)
    obs["cohort"] = "SKCM_GSE115978"

    X = sparse.csr_matrix(cnt.T.values.astype(np.float32))
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=cnt.index.astype(str).str.upper()))
    adata.var_names_make_unique()
    adata.write_h5ad(OUT_SC / "SKCM_GSE115978.h5ad", compression="gzip")
    print(f"  [OK] SKCM_GSE115978.h5ad: {adata.n_obs:,} cells x {adata.n_vars:,} genes | cell_types={obs['cell_type'].value_counts().to_dict()}")

    rows = []
    for pid, g in obs.groupby("patient_id"):
        n_tot = len(g)
        n_mal = int((g["cell_type"] == "Mal").sum())
        n_cd8 = int((g["cell_type"] == "T.CD8").sum())
        n_t = int(g["cell_type"].str.startswith("T.").sum())
        rows.append({
            "cohort": "SKCM_GSE115978",
            "cancer_type": "Melanoma",
            "patient_id": pid,
            "treatment_or_response": str(g["treatment.group"].iloc[0]),
            "n_cells_total": n_tot,
            "n_malignant": n_mal,
            "n_cd8_t": n_cd8,
            "n_all_t": n_t,
            "cd8_t_frac": round(n_cd8 / n_tot, 4) if n_tot else 0.0,
            "has_both_mal_and_cd8": (n_mal >= 20) and (n_cd8 >= 20),
        })
    return rows


def clean_gse120575():
    print("\n[2/3] Cleaning SKCM_GSE120575 (Sade-Feldman 2018 Melanoma anti-PD-1 + TISCH2)...", flush=True)
    tisch = pd.read_csv(RAW_SC / "TISCH2" / "SKCM_GSE120575_aPD1aCTLA4_CellMetainfo_table.tsv", sep="\t")
    tisch = tisch.set_index("Cell")

    tpm_path = RAW_SC / "SKCM_GSE120575" / "GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz"
    with gzip.open(tpm_path, "rt", errors="replace") as f:
        header_cells = [c.strip() for c in f.readline().rstrip("\r\n").split("\t")]
        _sample_line = f.readline()
        # Header has leading empty or gene col, followed by cell IDs; drop trailing empties
        cell_cols = [c for c in header_cells[1:] if c]
        keep_idx = np.array([i for i, c in enumerate(cell_cols) if c in tisch.index], dtype=np.int32)
        keep_cells = [cell_cols[i] for i in keep_idx]
        n_cells = len(keep_cells)
        print(f"  Streaming {len(cell_cols):,} columns -> keeping {n_cells:,} TISCH2-matched cells...", flush=True)

        genes = []
        row_data = []
        row_indices = []
        indptr = [0]
        n_total_cols = len(cell_cols)
        for line in f:
            tab = line.find("\t")
            if tab <= 0:
                continue
            gene = line[:tab].strip().upper()
            vals = np.fromstring(line[tab + 1:], dtype=np.float32, sep="\t")
            if vals.size < n_total_cols:
                continue
            sub = vals[keep_idx]
            nz = np.flatnonzero(sub)
            genes.append(gene)
            row_data.append(sub[nz])
            row_indices.append(nz.astype(np.int32))
            indptr.append(indptr[-1] + nz.size)

    data = np.concatenate(row_data) if row_data else np.array([], dtype=np.float32)
    indices = np.concatenate(row_indices) if row_indices else np.array([], dtype=np.int32)
    # gene x cell CSR -> transpose to cell x gene CSR
    X_gc = sparse.csr_matrix((data, indices, np.array(indptr, dtype=np.int64)), shape=(len(genes), n_cells))
    X_cg = X_gc.T.tocsr()
    obs = tisch.loc[keep_cells].copy()
    obs["cohort"] = "SKCM_GSE120575"

    adata = ad.AnnData(X=X_cg, obs=obs, var=pd.DataFrame(index=genes))
    adata.var_names_make_unique()
    adata.write_h5ad(OUT_SC / "SKCM_GSE120575.h5ad", compression="gzip")
    print(f"  [OK] SKCM_GSE120575.h5ad: {adata.n_obs:,} cells x {adata.n_vars:,} genes | Response={obs['Response'].value_counts().to_dict()}", flush=True)

    rows = []
    for pid, g in obs.groupby("Patient"):
        n_tot = len(g)
        maj = g["Celltype (major-lineage)"].astype(str)
        n_mal = int(maj.str.contains("Malignant", case=False).sum())
        n_cd8 = int(maj.str.contains("CD8", case=False).sum())
        n_t = int(maj.str.contains("CD8|CD4|Tprolif|Treg", case=False).sum())
        resp = str(g["Response"].iloc[0]) if "Response" in g.columns else "NA"
        trt = str(g["Treatment"].iloc[0]) if "Treatment" in g.columns else "NA"
        rows.append({
            "cohort": "SKCM_GSE120575",
            "cancer_type": "Melanoma",
            "patient_id": str(pid),
            "treatment_or_response": f"{trt} | {resp}",
            "n_cells_total": n_tot,
            "n_malignant": n_mal,
            "n_cd8_t": n_cd8,
            "n_all_t": n_t,
            "cd8_t_frac": round(n_cd8 / n_tot, 4) if n_tot else 0.0,
            "has_both_mal_and_cd8": (n_mal >= 20) and (n_cd8 >= 20),
        })
    return rows


def clean_gse132465_meta():
    print("\n[3/3] Cleaning CRC_GSE132465 (Lee 2020 CRC 23-patient 63k cells metadata)...")
    meta = pd.read_csv(RAW_SC / "CRC_GSE132465" / "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz", sep="\t")
    meta.to_parquet(OUT_SC / "CRC_GSE132465_cell_meta.parquet", index=False)
    print(f"  [OK] CRC_GSE132465_cell_meta.parquet: {len(meta):,} cells, {meta['Patient'].nunique()} patients")

    rows = []
    tumor_meta = meta[meta["Class"].astype(str).str.lower() == "tumor"]
    for pid, g in tumor_meta.groupby("Patient"):
        n_tot = len(g)
        ct = g["Cell_type"].astype(str)
        sub = g["Cell_subtype"].astype(str)
        n_mal = int((ct == "Epithelial cells").sum())
        n_cd8 = int(sub.str.contains("CD8", case=False).sum())
        n_t = int((ct == "T cells").sum())
        cms = sub[ct == "Epithelial cells"].value_counts().index[0] if n_mal > 0 else "NA"
        rows.append({
            "cohort": "CRC_GSE132465",
            "cancer_type": "Colorectal",
            "patient_id": str(pid),
            "treatment_or_response": f"Tumor | {cms}",
            "n_cells_total": n_tot,
            "n_malignant": n_mal,
            "n_cd8_t": n_cd8,
            "n_all_t": n_t,
            "cd8_t_frac": round(n_cd8 / n_tot, 4) if n_tot else 0.0,
            "has_both_mal_and_cd8": (n_mal >= 20) and (n_cd8 >= 20),
        })
    return rows


def main():
    clean_layer4_drugs()
    tme_rows = []
    tme_rows.extend(clean_gse115978())
    tme_rows.extend(clean_gse120575())
    tme_rows.extend(clean_gse132465_meta())
    tme_df = pd.DataFrame(tme_rows)
    tme_df.to_csv(OUT_SC / "pan_cancer_patient_tme_summary.csv", index=False, encoding="utf-8-sig")
    print("\n" + "=" * 72)
    print(f"LAYER 2 & LAYER 4 CLEANING COMPLETE: {len(tme_df)} patient tumors summarized across 3 scRNA-seq cohorts")
    print("=" * 72)
    print(tme_df.groupby("cohort")[["n_cells_total", "n_malignant", "n_cd8_t"]].sum().to_string())


if __name__ == "__main__":
    main()
