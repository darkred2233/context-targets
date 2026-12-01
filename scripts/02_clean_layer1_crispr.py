r"""
Layer 1 Cleaning Pipeline: Multi-Context Immune CRISPR Screens
Reads read-only raw archives/tables from data_raw\crispr_immune\
and produces standardized, context-labeled, direction-aligned tables in:
  data_processed\layer1_crispr\
    - screen_metadata.csv
    - immune_screens_long.parquet
    - immune_screens_zscore_matrix.parquet

Direction Conventions (strictly separated by perturbation_side):
  - Cancer_Cell: negative z_score = KO sensitizes tumor to immune/cytokine/CAR-T killing (candidate target);
                 positive z_score = KO confers resistance (e.g., B2M, IFNGR1, JAK1).
  - Immune_Cell: positive z_score = perturbation enhances T-cell fitness/cytokine/resistance to suppression;
                 negative z_score = impairs T-cell function (friendly-fire risk).
  * Note: Schmidt 2022 CRISPRa is explicitly tagged context_group='Primary_Tcell_CRISPRa' (activation, not KO)
    so downstream analyses never conflate CRISPRa with CRISPRi/KO.
"""
import csv
import io
import re
import tarfile
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RAW_IMM = ROOT / "data_raw" / "crispr_immune"
RAW_HUMAN = RAW_IMM / "human_studies"
OUT_DIR = ROOT / "data_processed" / "layer1_crispr"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def robust_zscore(vals: pd.Series) -> pd.Series:
    v = pd.to_numeric(vals, errors="coerce")
    med = np.nanmedian(v)
    mad = np.nanmedian(np.abs(v - med))
    if np.isfinite(mad) and mad > 1e-8:
        scale = 1.4826 * mad
    else:
        scale = np.nanstd(v)
    if not np.isfinite(scale) or scale < 1e-8:
        return pd.Series(np.nan, index=v.index)
    return (v - med) / scale


def clean_gene_symbol(s: pd.Series) -> pd.Series:
    return (
        s.astype(str)
        .str.strip()
        .str.replace(r"\s+\(\d+\)$", "", regex=True)
        .str.upper()
    )


def add_screen(records_meta, records_long, *, screen_id, study_id, pmid, species,
               perturbation_side, context_group, cell_line, control_arm,
               raw_score_type, direction_sign, gene_series, score_series, source_file):
    df = pd.DataFrame({
        "gene": clean_gene_symbol(gene_series),
        "raw_score": pd.to_numeric(score_series, errors="coerce"),
    })
    df = df.dropna(subset=["gene", "raw_score"])
    df = df[~df["gene"].isin(["", "NAN", "NONE", "-", "NA", "CONTROL", "NONTARGETING"])]
    df = df[~df["gene"].str.startswith(("NONTARGETING", "CTRL_", "INTERGENIC", "SAFE_", "NEG_CTRL"))]
    if df.empty:
        print(f"  [SKIP EMPTY] {screen_id}")
        return
    # Deduplicate by median per gene
    df = df.groupby("gene", as_index=False)["raw_score"].median()
    if len(df) < 50:
        print(f"  [SKIP TOO SMALL n={len(df)}] {screen_id}")
        return
    aligned = df["raw_score"] * float(direction_sign)
    z = robust_zscore(aligned)
    # Clip extreme numerical outliers at +/- 15 for stability while preserving rank
    z_clip = z.clip(-15.0, 15.0)
    rank_pct = aligned.rank(pct=True)

    df_out = pd.DataFrame({
        "screen_id": screen_id,
        "gene": df["gene"].values,
        "raw_score": df["raw_score"].astype(np.float32).values,
        "aligned_score": aligned.astype(np.float32).values,
        "z_score": z_clip.astype(np.float32).values,
        "rank_pct": rank_pct.astype(np.float32).values,
    })
    records_long.append(df_out)
    records_meta.append({
        "screen_id": screen_id,
        "study_id": study_id,
        "pmid": str(pmid),
        "species": species,
        "perturbation_side": perturbation_side,
        "context_group": context_group,
        "cell_line": cell_line,
        "control_arm": control_arm,
        "raw_score_type": raw_score_type,
        "direction_sign": direction_sign,
        "n_genes": len(df),
        "source_file": source_file,
    })


def parse_hagel_2022(meta, long_list):
    print("[1/7] Parsing Hagel 2022 (PDAC CAR-T: HuP-T3, KP4_MSLN)...")
    p = RAW_HUMAN / "Hagel_2022_CART_PDAC_TableS1.xlsx"
    for sheet, cline in [("HupT3", "HuP-T3"), ("KP4", "KP4_MSLN")]:
        df = pd.read_excel(p, sheet_name=sheet)
        gcol = df.columns[0]
        scol = [c for c in df.columns if "LCF" in str(c) or "LFC" in str(c)][0]
        add_screen(
            meta, long_list,
            screen_id=f"Hagel2022_CART_{cline}",
            study_id="Hagel_2022_CART_PDAC",
            pmid="36548402",
            species="Homo_sapiens",
            perturbation_side="Cancer_Cell",
            context_group="CAR-T_Coculture",
            cell_line=cline,
            control_arm="Untransduced_T_cells",
            raw_score_type=str(scol),
            direction_sign=1.0,  # Negative LFC = sensitization to CAR-T killing
            gene_series=df[gcol],
            score_series=df[scol],
            source_file=p.name,
        )


def parse_larson_2022(meta, long_list):
    print("[2/7] Parsing Larson 2022 (Solid tumor CAR-T resistance)...")
    p = RAW_HUMAN / "Larson_2022_CART_MOESM2.txt"
    df = pd.read_csv(p, sep="\t")
    # Aggregate sgRNA LFC to gene-level median
    gene_df = df.groupby("Gene", as_index=False)["LFC"].median()
    add_screen(
        meta, long_list,
        screen_id="Larson2022_CART_GBM_U87",
        study_id="Larson_2022_CART_SolidTumor",
        pmid="35418687",
        species="Homo_sapiens",
        perturbation_side="Cancer_Cell",
        context_group="CAR-T_Coculture",
        cell_line="U87_EGFR_CART",
        control_arm="Untreated_Control",
        raw_score_type="median_sgRNA_LFC",
        direction_sign=1.0,  # Positive LFC = CAR-T resistance (e.g. IFNGR1), negative = sensitization
        gene_series=gene_df["Gene"],
        score_series=gene_df["LFC"],
        source_file=p.name,
    )


def parse_frangieh_2021(meta, long_list):
    print("[3/7] Parsing Frangieh 2021 (Human melanoma IFN-gamma & TIL co-culture)...")
    p = RAW_HUMAN / "Frangieh_2021_IFNg_Tcell_MOESM3.xlsx"
    sheet_specs = [
        ("Supplementary Table 2a", "Frangieh2021_Intrinsic_D14vsD7", "Cancer_Intrinsic", "Day7_Control"),
        ("Supplementary Table 2c", "Frangieh2021_IFNg_vs_Ctrl", "Cytokine_IFN_TNF", "Day17_Control"),
        ("Supplementary Table 2e", "Frangieh2021_TIL_1to1_vs_Ctrl", "CTL_Coculture", "Day17_Control"),
        ("Supplementary Table 2g", "Frangieh2021_TIL_1to1_vs_IFNg", "CTL_vs_IFNg", "Day17_IFNg"),
        ("Supplementary Table 2i", "Frangieh2021_TIL_2to1_vs_Ctrl", "CTL_Coculture", "Day17_Control"),
        ("Supplementary Table 2k", "Frangieh2021_TIL_2to1_vs_IFNg", "CTL_vs_IFNg", "Day17_IFNg"),
        ("Supplementary Table 2m", "Frangieh2021_TIL_4to1_vs_Ctrl", "CTL_Coculture", "Day17_Control"),
        ("Supplementary Table 2o", "Frangieh2021_TIL_4to1_vs_IFNg", "CTL_vs_IFNg", "Day17_IFNg"),
    ]
    for sn, sid, ctx, ctrl in sheet_specs:
        df = pd.read_excel(p, sheet_name=sn, skiprows=3)
        if "id" not in df.columns:
            continue
        lfc_col = "neg|lfc" if "neg|lfc" in df.columns else [c for c in df.columns if "lfc" in str(c).lower()][0]
        add_screen(
            meta, long_list,
            screen_id=sid,
            study_id="Frangieh_2021_Melanoma_IFNg_TIL",
            pmid="33649592",
            species="Homo_sapiens",
            perturbation_side="Cancer_Cell",
            context_group=ctx,
            cell_line="Melanoma_PatientDerived",
            control_arm=ctrl,
            raw_score_type=f"MAGeCK_{lfc_col}",
            direction_sign=1.0,
            gene_series=df["id"],
            score_series=df[lfc_col],
            source_file=f"{p.name}::{sn}",
        )


def parse_patel_2017(meta, long_list):
    print("[4/7] Parsing Patel 2017 (Human Mel624 2CT CTL killing)...")
    p = RAW_HUMAN / "Patel_2017_Mel624_CTL_MOESM3.zip"
    with zipfile.ZipFile(p) as z:
        raw = z.read("nature23477-s3/SI Tab 1.xlsx")
    df = pd.read_excel(io.BytesIO(raw), skiprows=4)
    gcol = "gene_id" if "gene_id" in df.columns else df.columns[1]
    scol = "second most enriched score" if "second most enriched score" in df.columns else df.columns[2]
    add_screen(
        meta, long_list,
        screen_id="Patel2017_Mel624_2CT_CTL",
        study_id="Patel_2017_Mel624_CTL",
        pmid="28783722",
        species="Homo_sapiens",
        perturbation_side="Cancer_Cell",
        context_group="CTL_Coculture",
        cell_line="Mel624",
        control_arm="No_Tcell_Control",
        raw_score_type=str(scol),
        direction_sign=1.0,  # Positive enrichment = resistance to CTL killing
        gene_series=df[gcol],
        score_series=df[scol],
        source_file=f"{p.name}::SI Tab 1.xlsx",
    )


def parse_carnevale_2022(meta, long_list):
    print("[5/7] Parsing Carnevale 2022 (Primary human T cells under suppressive TME)...")
    p = RAW_HUMAN / "Carnevale_2022_PrimaryT_MOESM5.xlsx"
    for sn in ["Adenosine", "TGFb", "Cyclosporine", "Tacrolimus"]:
        df = pd.read_excel(p, sheet_name=sn)
        lfc_col = "pos|lfc" if "pos|lfc" in df.columns else "neg|lfc"
        add_screen(
            meta, long_list,
            screen_id=f"Carnevale2022_PrimaryT_{sn}",
            study_id="Carnevale_2022_PrimaryT_TME",
            pmid="36002574",
            species="Homo_sapiens",
            perturbation_side="Immune_Cell",
            context_group="Primary_Tcell_SuppressiveTME",
            cell_line="Primary_Human_Tcell",
            control_arm=f"Suppressive_{sn}",
            raw_score_type=f"MAGeCK_{lfc_col}",
            direction_sign=1.0,  # Positive LFC = KO boosts T-cell proliferation under suppression
            gene_series=df["id"],
            score_series=df[lfc_col],
            source_file=f"{p.name}::{sn}",
        )


def parse_schmidt_2022(meta, long_list):
    print("[6/7] Parsing Schmidt 2022 (Primary human T cells CRISPRa/CRISPRi)...")
    p = RAW_HUMAN / "Schmidt_2022_PrimaryT_GenomeWideScreens.zip"
    specs = [
        ("Genome-wide-screens/data/gene_summaries/mageck.test.CRISPRi.IFNG.gene_summary.txt",
         "Schmidt2022_PrimaryT_CRISPRi_IFNG", "Primary_Tcell_CRISPRi", "CD8_IFNG_High_vs_Low"),
        ("Genome-wide-screens/data/gene_summaries/mageck.test.CRISPRi.IL2.gene_summary.txt",
         "Schmidt2022_PrimaryT_CRISPRi_IL2", "Primary_Tcell_CRISPRi", "CD4_IL2_High_vs_Low"),
        ("Genome-wide-screens/data/gene_summaries/mageck.test.CRISPRa.IFNG.gene_summary.txt",
         "Schmidt2022_PrimaryT_CRISPRa_IFNG", "Primary_Tcell_CRISPRa", "CD8_IFNG_High_vs_Low"),
        ("Genome-wide-screens/data/gene_summaries/mageck.test.CRISPRa.IL2.gene_summary.txt",
         "Schmidt2022_PrimaryT_CRISPRa_IL2", "Primary_Tcell_CRISPRa", "CD4_IL2_High_vs_Low"),
    ]
    with zipfile.ZipFile(p) as z:
        for member, sid, ctx, ctrl in specs:
            if member not in z.namelist():
                continue
            df = pd.read_csv(io.BytesIO(z.read(member)), sep="\t")
            lfc_col = "pos|lfc" if "pos|lfc" in df.columns else "neg|lfc"
            add_screen(
                meta, long_list,
                screen_id=sid,
                study_id="Schmidt_2022_PrimaryT_CRISPRai",
                pmid="35113687",
                species="Homo_sapiens",
                perturbation_side="Immune_Cell",
                context_group=ctx,
                cell_line="Primary_Human_Tcell",
                control_arm=ctrl,
                raw_score_type=f"MAGeCK_{lfc_col}",
                direction_sign=1.0,  # Positive LFC = enriched in cytokine-HIGH bin
                gene_series=df["id"],
                score_series=df[lfc_col],
                source_file=f"{p.name}::{Path(member).name}",
            )


def parse_dubrot_2022_and_mouse_orcs(meta, long_list):
    print("[7/7] Parsing Dubrot 2022 (16 models ICB) & Mouse BioGRID ORCS 2.0.18 immune screens...")
    # Dubrot MOESM3 genome-wide LFCs (8 models x ICB_vs_NSG & WT_vs_NSG = 16 screens)
    p3 = RAW_HUMAN / "Dubrot_2022_NatImmunol_16models_MOESM3.xlsx"
    df3 = pd.read_excel(p3, sheet_name="Gencome screen fold changes")
    gcol = df3.columns[0]
    for col in df3.columns[1:]:
        model = col.split("_")[0]
        ctx = "InVivo_ICB" if "ICB" in col else "InVivo_WT_Immune"
        add_screen(
            meta, long_list,
            screen_id=f"Dubrot2022_{col}",
            study_id="Dubrot_2022_NatImmunol",
            pmid="36253520",
            species="Mus_musculus",
            perturbation_side="Cancer_Cell",
            context_group=ctx,
            cell_line=model,
            control_arm="NSG_Immunodeficient",
            raw_score_type="log2FC",
            direction_sign=1.0,
            gene_series=df3[gcol],
            score_series=df3[col],
            source_file=f"{p3.name}::Gencome screen fold changes",
        )

    # Dubrot MOESM4 NK depletion LFCs
    p4 = RAW_HUMAN / "Dubrot_2022_NatImmunol_16models_MOESM4.xlsx"
    df4 = pd.read_excel(p4, sheet_name="NK depletion screen_LFC")
    for col in df4.columns[1:]:
        model = col.split("_")[0]
        ctx = "InVivo_ICB_NKDepleted" if ("Asialo" in col or "NK1.1" in col) else "InVivo_ICB"
        add_screen(
            meta, long_list,
            screen_id=f"Dubrot2022_NKdep_{col.replace('+', '_plus_')}",
            study_id="Dubrot_2022_NatImmunol",
            pmid="36253520",
            species="Mus_musculus",
            perturbation_side="Cancer_Cell",
            context_group=ctx,
            cell_line=model,
            control_arm="NSG_Immunodeficient",
            raw_score_type="log2FC",
            direction_sign=1.0,
            gene_series=df4["Gene"],
            score_series=df4[col],
            source_file=f"{p4.name}::NK depletion screen_LFC",
        )

    # Mouse BioGRID ORCS 2.0.18 curated immune screens (from our index!)
    idx_csv = ROOT / "data_processed" / "layer1_mouse_orcs_immune_index.csv"
    orcs_tar = RAW_IMM / "BIOGRID-ORCS-ALL-mus_musculus-2.0.18.screens.tar.gz"
    idx_df = pd.read_csv(idx_csv)
    # Focus on clean proliferation/viability/tumorigenicity/immune screens (exclude unrelated non-immune or protein-only outliers if needed; keep all clearly immune-typed screens)
    keep_ctx = {
        "CTL_Coculture", "Cytokine_IFN_TNF", "InVivo_ICB_or_ImmunePressure",
        "NK_Coculture", "Primary_Tcell_or_Treg", "Macrophage_Phagocytosis"
    }
    sub_idx = idx_df[idx_df["context_group"].isin(keep_ctx)].copy()
    target_sids = {str(x): row for x, row in zip(sub_idx["screen_id"], sub_idx.to_dict("records"))}

    with tarfile.open(orcs_tar, "r:gz") as tf:
        for member in tf.getmembers():
            m = re.search(r"SCREEN_(\d+)-", member.name)
            if not m:
                continue
            sid = m.group(1)
            if sid not in target_sids:
                continue
            # Freeman 2019 (1838, 1839) is parsed with signed SCORE.4 Log2FC in parse_loso_expansion_screens
            if sid in {"1838", "1839"}:
                continue
            info = target_sids[sid]
            df = pd.read_csv(io.BytesIO(tf.extractfile(member).read()), sep="\t", low_memory=False)
            if "OFFICIAL_SYMBOL" not in df.columns or "SCORE.1" not in df.columns:
                continue
            # BioGRID ORCS SCORE.1 is primary effect (LFC / DrugZ / MAGeCK beta / Z-score); skip if p-value/rank only
            s1_type = str(info.get("score_1_type", ""))
            score_col = "SCORE.1"
            if any(k in s1_type.lower() for k in ["p-value", "pvalue", "fdr", "rank"]) and "SCORE.2" in df.columns:
                s2_type = str(info.get("score_2_type", ""))
                if any(k in s2_type.lower() for k in ["lfc", "fold", "z", "beta", "normz", "score"]):
                    score_col = "SCORE.2"
                    s1_type = s2_type
            # Determine direction_sign: for DrugZ/LFC/Beta in Cancer_Cell, negative = sensitization (+1.0)
            # For MAGeCK RRA score (always positive) skip unless LFC is present
            if "rra" in s1_type.lower() or "p-value" in s1_type.lower():
                continue
            author_clean = re.sub(r"[^A-Za-z0-9]+", "", str(info.get("author", "")).split()[0])
            cline_clean = re.sub(r"[^A-Za-z0-9]+", "_", str(info.get("cell_line", "")))[:20].strip("_")
            ctx_map = {
                "InVivo_ICB_or_ImmunePressure": "InVivo_ICB",
                "Primary_Tcell_or_Treg": "Primary_Tcell" if "treg" not in str(info.get("cell_line", "")).lower() else "Primary_Treg",
            }
            ctx = ctx_map.get(info["context_group"], info["context_group"])
            add_screen(
                meta, long_list,
                screen_id=f"ORCS_MM_{sid}_{author_clean}_{cline_clean}",
                study_id=f"{author_clean}_PMID{info.get('pmid', '')}",
                pmid=str(info.get("pmid", "")),
                species="Mus_musculus",
                perturbation_side=info["perturbation_side"],
                context_group=ctx,
                cell_line=str(info.get("cell_line", "")),
                control_arm=str(info.get("condition_name", ""))[:80],
                raw_score_type=s1_type,
                direction_sign=1.0,
                gene_series=df["OFFICIAL_SYMBOL"],
                score_series=df[score_col],
                source_file=f"BIOGRID-ORCS-2.0.18::SCREEN_{sid}",
            )


def parse_loso_expansion_screens(meta, long_list):
    """
    [8/8] Parse verified genome-wide bidirectional screens & independent external validation panels
    for full multi-context cross-study LOSO benchmarking (CAR-T, CTL, InVivo, IFN-gamma, NK, Primary T).
    """
    print("[8/8] Parsing LOSO expansion genome-wide screens & external validation panels...")
    exp_dir = RAW_IMM / "loso_expansion"

    # 8.1 Wang et al. 2021 (Cancer Discovery, PMID 33328249): Human GBM GSCs (PBT030-2, PBT036) + IL13Ra2 CAR-T
    #     and reciprocal primary human CAR-T cell screen (Donor 1 & Donor 2)
    p_wang = exp_dir / "Wang_2021_CART" / "22540478_21598290cd201243-sup-250070_2_supp_6750378_qkf4tc.xlsx"
    if p_wang.exists():
        df_gsc = pd.read_excel(p_wang, sheet_name="GSC CRISPR screen", skiprows=1)
        for cline, sid, c_co, c_mo in [
            ("PBT030-2", "Wang2021_CART_PBT030", "PBT030-2 co-culture vs. Time 0", "PBT030-2 monoculture vs. Time 0"),
            ("PBT036", "Wang2021_CART_PBT036", "PBT036 co-culture vs. Time 0", "PBT036 monoculture vs. Time 0"),
        ]:
            delta_beta = pd.to_numeric(df_gsc[c_co], errors="coerce") - pd.to_numeric(df_gsc[c_mo], errors="coerce")
            add_screen(
                meta, long_list,
                screen_id=sid,
                study_id="Wang_2021_CancerDisc_CART",
                pmid="33328249",
                species="Homo_sapiens",
                perturbation_side="Cancer_Cell",
                context_group="CAR-T_Coculture",
                cell_line=cline,
                control_arm="Monoculture_Matched_DeltaBeta",
                raw_score_type="MAGeCK_MLE_DeltaBeta",
                direction_sign=1.0,  # Negative delta-beta = sensitization to IL13Ra2 CAR-T (e.g. RELA, NPLOC4, SLC7A5)
                gene_series=df_gsc["Gene"],
                score_series=delta_beta,
                source_file=f"{p_wang.name}::GSC CRISPR screen",
            )
        df_ct = pd.read_excel(p_wang, sheet_name="CAR T cell CRISPR screen", skiprows=1)
        for donor, c_co, c_mo in [
            ("D1", "Donor 1 CAR T co-culture vs. Time 0", "Donor 1 CAR T monoculture vs. Time 0"),
            ("D2", "Donor 2 CAR T co-culture vs. Time 0", "Donor 2 CAR T monoculture vs. Time 0"),
        ]:
            delta_b = pd.to_numeric(df_ct[c_co], errors="coerce") - pd.to_numeric(df_ct[c_mo], errors="coerce")
            add_screen(
                meta, long_list,
                screen_id=f"Wang2021_PrimaryCART_{donor}",
                study_id="Wang_2021_CancerDisc_CART",
                pmid="33328249",
                species="Homo_sapiens",
                perturbation_side="Immune_Cell",
                context_group="Primary_Tcell_CART_Fitness",
                cell_line=f"Primary_Human_CART_{donor}",
                control_arm="CAR_T_Monoculture_Matched",
                raw_score_type="MAGeCK_MLE_DeltaBeta",
                direction_sign=1.0,
                gene_series=df_ct["Gene"],
                score_series=delta_b,
                source_file=f"{p_wang.name}::CAR T cell CRISPR screen",
            )

    # 8.2 Feng et al. 2024 (PNAS, PMID 39298484): Mouse genome-wide mTKO in vivo immune screens (MC38, EMT6)
    p_feng = exp_dir / "Feng_2024_PNAS" / "pnas.2406325121.sd02.xlsx"
    if p_feng.exists():
        for cline, ctrl in [("MC38", "C57BL6_vs_InVitro_T24"), ("EMT6", "BALBc_vs_InVitro_T24")]:
            df_f = pd.read_excel(p_feng, sheet_name=cline)
            add_screen(
                meta, long_list,
                screen_id=f"Feng2024_InVivo_{cline}",
                study_id="Feng_2024_PNAS_InVivo",
                pmid="39298484",
                species="Mus_musculus",
                perturbation_side="Cancer_Cell",
                context_group="InVivo_WT_Immune",
                cell_line=cline,
                control_arm=ctrl,
                raw_score_type="DrugZ_normZ",
                direction_sign=1.0,  # Negative normZ = depleted in immunocompetent host vs in vitro
                gene_series=df_f["GENE"],
                score_series=df_f["normZ"],
                source_file=f"{p_feng.name}::{cline}",
            )

    # 8.3 Human BioGRID ORCS 2.0.18 curated bidirectional signed genome-wide screens:
    #     - Zhang 2022 (PMID 35688159): Human D10 melanoma + CD8+ T cells (2139) & NK cells (2140)
    #       Note: BioGRID ORCS ingested European-formatted LFCs with |LFC|>=1.0 scaled by 10,000 (e.g. -14416 -> -1.4416).
    #     - Pech 2019 (PMID 31452512): Human K-562 + NK cells (1155, 1160)
    #     - Shifrut 2018 (PMID 30449619): Primary human CD8+ T cell proliferation/adenosine (1107, 1109, 1110)
    orcs_hs = RAW_IMM / "BIOGRID-ORCS-ALL-homo_sapiens-2.0.18.screens.tar.gz"
    if orcs_hs.exists():
        hs_specs = {
            "2139": ("Zhang2022_CTL_D10", "Zhang_2022_Nature_D10", "35688159", "Cancer_Cell", "CTL_Coculture", "D10", "CD8_T_cells", "SCORE.5", "MAGeCK_Log2FC", True),
            "2140": ("Zhang2022_NK_D10", "Zhang_2022_Nature_D10", "35688159", "Cancer_Cell", "NK_Coculture", "D10", "NK_cells", "SCORE.5", "MAGeCK_Log2FC", True),
            "1155": ("Pech2019_NK_K562_1", "Pech_2019_eLife_NK", "31452512", "Cancer_Cell", "NK_Coculture", "K-562", "NK_cells_rep1", "SCORE.5", "MAGeCK_Log2FC", False),
            "1160": ("Pech2019_NK_K562_2", "Pech_2019_eLife_NK", "31452512", "Cancer_Cell", "NK_Coculture", "K-562", "NK_cells_rep2", "SCORE.5", "MAGeCK_Log2FC", False),
            "1107": ("Shifrut2018_PrimaryT_Prolif1", "Shifrut_2018_Cell_PrimaryT", "30449619", "Immune_Cell", "Primary_Tcell_Proliferation", "Primary_Human_CD8T", "Dividing_vs_NonDividing_1", "SCORE.5", "MAGeCK_Log2FC", False),
            "1109": ("Shifrut2018_PrimaryT_Prolif2", "Shifrut_2018_Cell_PrimaryT", "30449619", "Immune_Cell", "Primary_Tcell_Proliferation", "Primary_Human_CD8T", "Dividing_vs_NonDividing_2", "SCORE.4", "MAGeCK_Log2FC", False),
            "1110": ("Shifrut2018_PrimaryT_Adenosine", "Shifrut_2018_Cell_PrimaryT", "30449619", "Immune_Cell", "Primary_Tcell_SuppressiveTME", "Primary_Human_CD8T", "Suppressive_CGS21680", "SCORE.4", "MAGeCK_Log2FC", False),
        }
        with tarfile.open(orcs_hs, "r:gz") as tf:
            for member in tf.getmembers():
                m = re.search(r"SCREEN_(\d+)-", member.name)
                if not m or m.group(1) not in hs_specs:
                    continue
                sid = m.group(1)
                sc_id, st_id, pmid, pside, ctx, cline, ctrl, scol, stype, fix_eu = hs_specs[sid]
                df_h = pd.read_csv(io.BytesIO(tf.extractfile(member).read()), sep="\t", low_memory=False)
                vals = pd.to_numeric(df_h[scol], errors="coerce")
                if fix_eu:
                    vals = pd.Series(np.where(vals.abs() >= 1000.0, vals / 10000.0, vals), index=vals.index)
                add_screen(
                    meta, long_list,
                    screen_id=sc_id,
                    study_id=st_id,
                    pmid=pmid,
                    species="Homo_sapiens",
                    perturbation_side=pside,
                    context_group=ctx,
                    cell_line=cline,
                    control_arm=ctrl,
                    raw_score_type=stype,
                    direction_sign=1.0,
                    gene_series=df_h["OFFICIAL_SYMBOL"],
                    score_series=vals,
                    source_file=f"BIOGRID-ORCS-HS-2.0.18::SCREEN_{sid}",
                )

    # 8.4 Mouse BioGRID ORCS 2.0.18 signed multi-column recoveries:
    #     - Freeman 2019 (PMID 31509742): B16-F10 + IFN-gamma (1839) & NK (1838) via SCORE.4 Log2FC
    #     - Martin 2021 (PMID 34529489): 7,253-gene 4T1 & CT26 adaptive in vivo immune contrast (WT - SCID)
    orcs_mm = RAW_IMM / "BIOGRID-ORCS-ALL-mus_musculus-2.0.18.screens.tar.gz"
    if orcs_mm.exists():
        mm_cache = {}
        needed = {"1838", "1839", "2171", "2172", "2177", "2178"}
        with tarfile.open(orcs_mm, "r:gz") as tf:
            for member in tf.getmembers():
                m = re.search(r"SCREEN_(\d+)-", member.name)
                if m and m.group(1) in needed:
                    mm_cache[m.group(1)] = pd.read_csv(io.BytesIO(tf.extractfile(member).read()), sep="\t", low_memory=False)
        for sid, sc_id, ctx, ctrl in [
            ("1839", "Freeman2019_IFNg_B16", "Cytokine_IFN_TNF", "Interferon gamma"),
            ("1838", "Freeman2019_NK_B16", "NK_Coculture", "NK_cells"),
        ]:
            if sid in mm_cache:
                d = mm_cache[sid]
                add_screen(
                    meta, long_list,
                    screen_id=sc_id,
                    study_id="Freeman_PMID31509742",
                    pmid="31509742",
                    species="Mus_musculus",
                    perturbation_side="Cancer_Cell",
                    context_group=ctx,
                    cell_line="B16-F10",
                    control_arm=ctrl,
                    raw_score_type="MAGeCK_Log2FC",
                    direction_sign=1.0,
                    gene_series=d["OFFICIAL_SYMBOL"],
                    score_series=d["SCORE.4"],
                    source_file=f"BIOGRID-ORCS-MM-2.0.18::SCREEN_{sid}::SCORE.4",
                )
        # Martin 2021 (7,253-gene targeted panel: WT immunocompetent - SCID immunodeficient)
        for cline, s_wt, s_sc, scol in [("4T1", "2171", "2172", "SCORE.5"), ("CT26", "2177", "2178", "SCORE.2")]:
            if s_wt in mm_cache and s_sc in mm_cache:
                g_wt = mm_cache[s_wt].groupby(clean_gene_symbol(mm_cache[s_wt]["OFFICIAL_SYMBOL"]))[scol].median()
                g_sc = mm_cache[s_sc].groupby(clean_gene_symbol(mm_cache[s_sc]["OFFICIAL_SYMBOL"]))[scol].median()
                diff = (pd.to_numeric(g_wt, errors="coerce") - pd.to_numeric(g_sc, errors="coerce")).dropna()
                add_screen(
                    meta, long_list,
                    screen_id=f"Martin2021_InVivo_{cline}_WTvsSCID",
                    study_id="Martin_2021_Science_InVivo",
                    pmid="34529489",
                    species="Mus_musculus",
                    perturbation_side="Cancer_Cell",
                    context_group="InVivo_WT_Immune",
                    cell_line=cline,
                    control_arm="BALBc_WT_vs_SCID",
                    raw_score_type="Delta_Log2FC_WT_minus_SCID",
                    direction_sign=1.0,
                    gene_series=pd.Series(diff.index),
                    score_series=pd.Series(diff.values),
                    source_file=f"BIOGRID-ORCS-MM-2.0.18::SCREEN_{s_wt}_minus_{s_sc}",
                )

    # 8.5 Sheffer et al. 2021 (Nature Genetics, PMID 34253920): Human CRC (HT-29, SW620, HCT-15) + NK cells
    p_shef = RAW_HUMAN / "Sheffer_2021_NK_NatGenet_MOESM3.xlsx"
    if p_shef.exists():
        for cline, sn in [("HT-29", "Table S4 readcounts HT29"), ("SW620", "Table S4 readcounts SW620"), ("HCT-15", "Table S4 readcounts HCT15")]:
            df_s = pd.read_excel(p_shef, sheet_name=sn)
            id_col = df_s.columns[0]
            ctrl_cols = [c for c in df_s.columns if "CTRL" in str(c).upper()]
            nk_cols = [c for c in df_s.columns if "NK" in str(c).upper()]
            genes = df_s[id_col].astype(str).str.split(r"[_-]").str[0]
            ctrl_cpm = df_s[ctrl_cols].apply(lambda col: pd.to_numeric(col, errors="coerce") / pd.to_numeric(col, errors="coerce").sum() * 1e6).mean(axis=1)
            nk_cpm = df_s[nk_cols].apply(lambda col: pd.to_numeric(col, errors="coerce") / pd.to_numeric(col, errors="coerce").sum() * 1e6).mean(axis=1)
            lfc = np.log2((nk_cpm + 1.0) / (ctrl_cpm + 1.0))
            add_screen(
                meta, long_list,
                screen_id=f"Sheffer2021_NK_{cline.replace('-', '')}",
                study_id="Sheffer_2021_NatGenet_NK",
                pmid="34253920",
                species="Homo_sapiens",
                perturbation_side="Cancer_Cell",
                context_group="NK_Coculture",
                cell_line=cline,
                control_arm="No_NK_Control",
                raw_score_type="CPM_median_sgRNA_Log2FC",
                direction_sign=1.0,
                gene_series=genes,
                score_series=lfc,
                source_file=f"{p_shef.name}::{sn}",
            )

    # 8.6 Ramos et al. 2023 (Nature Communications, PMID 38052854): 1,021-gene Mouse B-ALL CD19 CAR-T validation panel
    p_ram = exp_dir / "Ramos_2023_NatCommun_MOESM4.xlsx"
    if p_ram.exists():
        df_r = pd.read_excel(p_ram)
        ram_specs = [
            ("cd19_1to2_v_egfr_1to2.mageck.lfc", "Ramos2023_CART_InVitro_1to2", "CAR-T_Coculture", "EGFR_CART_1to2"),
            ("cd19_1to10_v_egfr_1to10.mageck.lfc", "Ramos2023_CART_InVitro_1to10", "CAR-T_Coculture", "EGFR_CART_1to10"),
            ("SP_cd19.10m_v_egfr.15m.mageck.lfc", "Ramos2023_CART_InVivo_SP", "CAR-T_InVivo", "EGFR_CART_Spleen"),
            ("BM_cd19.10m_v_egfr.15m.mageck.lfc", "Ramos2023_CART_InVivo_BM10m", "CAR-T_InVivo", "EGFR_CART_BM10m"),
            ("BM_cd19.15m_v_egfr.15m.mageck.lfc", "Ramos2023_CART_InVivo_BM15m", "CAR-T_InVivo", "EGFR_CART_BM15m"),
        ]
        for col, sid, ctx, ctrl in ram_specs:
            if col in df_r.columns:
                add_screen(
                    meta, long_list,
                    screen_id=sid,
                    study_id="Ramos_2023_NatCommun_CART",
                    pmid="38052854",
                    species="Mus_musculus",
                    perturbation_side="Cancer_Cell",
                    context_group=ctx,
                    cell_line="Mouse_BALL",
                    control_arm=ctrl,
                    raw_score_type="MAGeCK_LFC",
                    direction_sign=1.0,
                    gene_series=df_r["Gene"],
                    score_series=df_r[col],
                    source_file=f"{p_ram.name}::{col}",
                )

    # Additional genome-wide signed tumor contrasts reviewed in the public ICRAFT catalogue.
    import importlib
    catalogue = importlib.import_module("01b_icraft_audit")
    manifest = catalogue.OUT / "icraft_qc.csv"
    if manifest.exists():
        accepted = pd.read_csv(manifest).query("reason == 'admit'")
        sources = pd.read_csv(catalogue.RAW / "getGeneSummary.csv").set_index("icraftId")
        for entry in accepted.itertuples():
            source = sources.loc[entry.icraftId]
            values = catalogue.scores(catalogue.RAW / (entry.icraftId + ".tsv.gz"))
            assert len(values) == entry.n and 0.40 <= (values < 0).mean() <= 0.60
            add_screen(meta, long_list, screen_id="ICRAFT_" + entry.icraftId,
                       study_id=f"ICRAFT_PMID{entry.pmid}", pmid=entry.pmid,
                       species={"human":"Homo_sapiens","mouse":"Mus_musculus"}[source.organism],
                       perturbation_side="Cancer_Cell", context_group=entry.context,
                       cell_line=source.model, control_arm=source.control,
                       raw_score_type="MAGeCK_median_LFC_treatment_minus_control", direction_sign=1.0,
                       gene_series=pd.Series(values.index), score_series=pd.Series(values.to_numpy()),
                       source_file=f"ICRAFT/{entry.icraftId}.tsv.gz::{source.studyName}")



def main():
    meta = []
    long_list = []
    parse_hagel_2022(meta, long_list)
    parse_larson_2022(meta, long_list)
    parse_frangieh_2021(meta, long_list)
    parse_patel_2017(meta, long_list)
    parse_carnevale_2022(meta, long_list)
    parse_schmidt_2022(meta, long_list)
    parse_dubrot_2022_and_mouse_orcs(meta, long_list)
    parse_loso_expansion_screens(meta, long_list)

    meta_df = pd.DataFrame(meta)
    long_df = pd.concat(long_list, ignore_index=True)
    # Build wide gene x screen Z-score matrix
    wide_df = long_df.pivot(index="gene", columns="screen_id", values="z_score")

    meta_df.to_csv(OUT_DIR / "screen_metadata.csv", index=False, encoding="utf-8-sig")
    long_df.to_parquet(OUT_DIR / "immune_screens_long.parquet", index=False)
    wide_df.to_parquet(OUT_DIR / "immune_screens_zscore_matrix.parquet")

    print("\n" + "=" * 72)
    print(f"LAYER 1 CLEANING COMPLETE: {len(meta_df)} screens, {len(wide_df):,} unique genes, {len(long_df):,} gene-screen rows")
    print("=" * 72)
    print("\nScreens by (perturbation_side, context_group, species):")
    print(meta_df.groupby(["perturbation_side", "context_group", "species"]).size().to_string())


if __name__ == "__main__":
    main()
