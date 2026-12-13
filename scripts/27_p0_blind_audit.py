"""P0 stage 1: file metadata, label coverage and immutable local seal. No effect columns."""

import csv
import gzip
import hashlib
import io
import json
import zipfile
from collections import Counter
from pathlib import Path

import openpyxl
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data_raw/crispr_lockbox_r3"
OUT = ROOT / "results/tables/p0_p1"
SEAL = OUT / "p0_blind_seal.json"
MASTER = ROOT / "results/tables/r3_translational/t1b_deployment_gates_master.csv"
HISTORY = ROOT / "results/tables/router/r1_h3_gene_level.csv"
APPLICABLE = ("CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "Cytokine_TNFa")
CONTEXTS = [*APPLICABLE, "CAR-T_Coculture", "InVivo_WT_Immune"]
FILES = {
    "MGI": "HOM_ProteinCoding.rpt",
    "HGNC": "hgnc_complete_set.txt",
    "CT2A": "PMC11599368/401_2024_2831_MOESM8_ESM.xlsx",
    "HCT116": "PMC10586807/elife-84314-fig3-data1.xlsx",
    "Dufva": "archives/1-s2.0-S1074761323004909-mmc5.xlsx",
    "H929": "archives/41467_2024_45561_MOESM4_ESM.xlsx",
    "KPC3": "kpc3_2023/sciadv.adf9915_tables_s1_to_s3.zip",
    "Vasan": "vasan_2026/40170_2026_426_MOESM1_ESM.xlsx",
    "PBS": "ptdss1_2025/GSE235588_PBS_counts.csv.gz",
    "PD1": "ptdss1_2025/GSE235588_PD1_counts.csv.gz",
    "input": "ptdss1_2025/GSE235588_plasmid_and_cell_pool_counts.csv.gz",
    "GSC": "archives/GSE175862_Bernareggi_et_al.__CRISPR_Screen_Hits_and_scores.csv.gz",
}
URL = {
    "MGI": "https://www.informatics.jax.org/downloads/reports/HOM_ProteinCoding.rpt",
    "HGNC": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
    "Dufva": "https://ars.els-cdn.com/content/image/",
    "GSC": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE175nnn/GSE175862/suppl/",
}
for k, pmc in {
    "CT2A": 11599368,
    "HCT116": 10586807,
    "H929": 10866908,
    "KPC3": 10348683,
    "Vasan": 13104462,
}.items():
    URL[k] = f"https://pmc-oa-opendata.s3.amazonaws.com/PMC{pmc}.1/"
for k in ["PBS", "PD1", "input"]:
    URL[k] = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235588/suppl/"

# study, unique arm, context, status, source, sheet, header row, gene field, signed readout.
ARMS = [
    (
        "39592459",
        "CT2A_T",
        "CTL_Coculture",
        "primary",
        "CT2A",
        "3 - CTL screen",
        1,
        "feature",
        "lfc",
    ),
    (
        "39592459",
        "CT2A_NK",
        "NK_Coculture",
        "primary",
        "CT2A",
        "4 - NK screen",
        1,
        "feature",
        "lfc",
    ),
    (
        "37732732",
        "HCT116",
        "CTL_Coculture",
        "primary",
        "HCT116",
        "Sheet 1",
        1,
        "id",
        "KO_score",
    ),
    (
        "38355622",
        "H929",
        "NK_ADCC",
        "primary",
        "H929",
        0,
        1,
        "Gene",
        "Treatment-Control",
    ),
    (
        "40929270",
        "MB49",
        "InVivo_ICB",
        "primary",
        "PBS",
        "",
        0,
        "label",
        "paired_counts",
    ),
    (
        "35393416",
        "GSC_pool",
        "NK_Coculture",
        "direction_pending",
        "GSC",
        "",
        1,
        "",
        "Screen score",
    ),
    (
        "41840739",
        "KP",
        "InVivo_ICB",
        "coverage_pending",
        "Vasan",
        "Primary Screen Gene Score",
        1,
        "Gene",
        "Differential Gene Score",
    ),
]
for sheet in [
    "E. MOLM14 LOF",
    "F. SUDHL4 LOF",
    "H. MM1S LOF",
    "I. LP1 LOF",
    "J. KMS11 LOF (KHYG1)",
    "D. K562 LOF",
    "G. NALM6 LOF",
]:
    arm = sheet.split()[1]
    ARMS.append(
        (
            "38091953",
            arm,
            "NK_Coculture",
            "same_model" if arm in ["K562", "NALM6"] else "primary",
            "Dufva",
            sheet,
            1,
            "id",
            "avgfc" if sheet[0] in "HIJ" else "neg|lfc",
        )
    )
for state in ["epi", "mes"]:
    ARMS.append(
        (
            "37450593",
            "KPC3_" + state,
            "CTL_Coculture",
            "lineage_pending",
            "KPC3",
            state + "_T gene_summary",
            2,
            "id",
            "neg|lfc",
        )
    )


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table():
    return pd.DataFrame(
        ARMS,
        columns=[
            "pmid",
            "arm",
            "context",
            "status",
            "source",
            "sheet",
            "header",
            "gene",
            "score",
        ],
    )


def deployment():
    d = pd.read_csv(MASTER)
    if not d.frozen_commit.str.startswith("aba3f13").all() or d.gene.duplicated().any():
        raise ValueError("T1b master not uniquely frozen")
    d = d[d.Global_Immune_Avg.le(-2) & d.measured_contexts.ge(2)].copy()
    d["alarm"] = d.r1_tier.isin(["A1", "A2"])
    if not d.alarm.eq(
        (d[CONTEXTS].max(axis=1) >= 2.5) & (d[CONTEXTS].min(axis=1) <= -2.5)
    ).all():
        raise ValueError("Unexpected R1 labels")
    old = pd.read_csv(HISTORY).query("fold=='strict'")
    d["seen_h3"] = d.gene.isin(old.gene)
    d["seen_alarm"] = d.gene.isin(old[old.tier.isin(["A1", "A2"])].gene)
    d["peak"] = d[CONTEXTS].max(axis=1)
    d["sd"] = d[CONTEXTS].std(axis=1, ddof=0)
    return d.set_index("gene")[
        ["alarm", "seen_h3", "seen_alarm", "Global_Immune_Avg", "peak", "sd", *CONTEXTS]
    ].sort_index()


def orthology():
    m = pd.read_csv(
        DATA / FILES["MGI"], sep="\t", header=None, dtype=str, keep_default_na=False
    )
    syms = pd.read_csv(
        DATA / FILES["HGNC"],
        sep="\t",
        usecols=["symbol", "status"],
        keep_default_na=False,
    )
    human = set(syms.loc[syms.status.eq("Approved"), "symbol"])
    m = m[~m[1].duplicated(False) & ~m[4].duplicated(False) & m[4].isin(human)]
    return dict(zip(m[1], m[4])), human


def workbook(key):
    path = DATA / FILES[key]
    if key == "KPC3":
        with zipfile.ZipFile(path) as z:
            path = io.BytesIO(z.read("adf9915_Table_S1.xlsx"))
    return openpyxl.load_workbook(path, read_only=True, data_only=True)


def mb_labels():
    def labels(key):
        with gzip.open(DATA / FILES[key], "rt", encoding="utf-8-sig") as f:
            return {r[0] for r in csv.reader(f) if r and r[0].startswith("ENSMUSG")}

    return labels("PBS") & labels("PD1") & labels("input")


def labels(rec, books):
    if rec.source == "PBS":
        return {name.split("_")[1] for name in mb_labels()}
    if rec.source == "GSC":
        with gzip.open(DATA / FILES["GSC"], "rt", encoding="utf-8-sig") as f:
            it = csv.reader(f)
            next(it)
            return {r[0].strip() for r in it if r}
    if rec.source not in books:
        books[rec.source] = workbook(rec.source)
    wb = books[rec.source]
    sh = wb.worksheets[rec.sheet] if isinstance(rec.sheet, int) else wb[rec.sheet]
    sh.reset_dimensions()
    rows = sh.iter_rows(min_row=rec.header, max_col=1, values_only=True)
    if next(rows)[0] != rec.gene:
        raise ValueError(rec.arm)
    counts = Counter(v.strip() for (v,) in rows if isinstance(v, str) and v.strip())
    return {v for v, n in counts.items() if n == 1}


def index_sets():
    mouse, human = orthology()
    sets = {}
    books = {}
    for r in table().itertuples():
        names = labels(r, books)
        sets[r.arm] = (
            {mouse[g] for g in names if g in mouse}
            if r.source in ["CT2A", "PBS", "KPC3", "Vasan"]
            else names & human
        )
    for wb in books.values():
        wb.close()
    return sets


def hashes(paths):
    return {p.relative_to(ROOT).as_posix(): digest(p) for p in paths}


def verify(path=SEAL):
    entries = json.loads(path.read_text(encoding="utf-8"))
    for key, sha in entries.items():
        if digest(ROOT / key) != sha:
            raise ValueError(f"Seal mismatch: {key}")


def lock():
    OUT.mkdir(parents=True, exist_ok=True)
    if SEAL.exists():
        verify()
        print("Existing blind seal verified")
        return
    if (
        digest(MASTER)
        != "89a42934d806f814d0218db19ae32f5a03639d604f221c72a7d3711e01891fb0"
    ):
        raise ValueError("T1b input changed")
    source = OUT / "p0_sources.csv"
    arms = OUT / "p0_arms_plan.csv"
    pool = OUT / "p0_training_only.csv"
    pd.DataFrame(
        [
            dict(
                key=k,
                path=v,
                sha256=digest(DATA / v),
                url=URL[k] if k in ["MGI", "HGNC"] else URL[k] + Path(v).name,
            )
            for k, v in FILES.items()
        ]
    ).to_csv(source, index=False)
    table().to_csv(arms, index=False)
    deployment().to_csv(pool)
    paths = [
        ROOT / "docs/P0_P1_分析方案.md",
        ROOT / "docs/P0_外部清洗规则.md",
        Path(__file__).resolve(),
        MASTER,
        HISTORY,
        source,
        arms,
        pool,
        *[DATA / v for v in FILES.values()],
    ]
    with SEAL.open("x", encoding="utf-8") as out:
        json.dump(hashes(paths), out, indent=2, ensure_ascii=False)


def coverage():
    verify()
    d = deployment()
    sets = index_sets()
    rows = []
    for r in table().itertuples():
        genes = sets[r.arm]
        s = d[d.index.isin(genes)]
        k = int(s.alarm.sum())
        rows.append(
            dict(
                pmid=r.pmid,
                arm=r.arm,
                context=r.context,
                status=r.status,
                mapped=len(genes),
                alarm=k,
                other=len(s) - k,
                new_alarm=int((s.alarm & ~s.seen_h3).sum()),
                new_other=int((~s.alarm & ~s.seen_h3).sum()),
                both=r.status == "primary" and len(genes) >= 1000 and 0 < k < len(s),
            )
        )
    result = pd.DataFrame(rows)
    result.to_csv(OUT / "p0_blind_coverage.csv", index=False)
    print(result.to_string(index=False))
    return result


if __name__ == "__main__":
    lock()
    coverage()
