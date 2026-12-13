from importlib import import_module
import pandas as pd
import hashlib

pub = import_module("31b_r4_pubmed")
tr = pub.tr
# Focused abstract adjudication. Two strata distinguish genetic ablation from drugs.
PRECLINICAL = {
    "USP4": (
        "38556105",
        "Genetic suppression",
        "CRC mouse ICB response after tumor knockdown",
    ),
    "PTPRT": (
        "39231239",
        "Genetic loss",
        "NSCLC loss model. Tumor suppressor, not a treatment recommendation",
    ),
    "PGAM5": (
        "39773565",
        "Genetic loss",
        "HCC model; checkpoint response after tumor loss",
    ),
    "TTLL12": (
        "40461158",
        "Genetic suppression",
        "Murine response after downregulation",
    ),
    "ETV5": (
        "41651988",
        "Genetic loss",
        "Ablation in tumor models with checkpoint therapy",
    ),
    "ZBTB21": ("41655210", "Genetic loss", "Murine combination study with ablation"),
    "ZNF737": ("41785601", "Genetic suppression", "Humanized bladder tumor model"),
    "DOT1L": ("41912776", "Genetic loss", "HCC with genetic and inhibitor evidence"),
    "ARID3A": (
        "42230325",
        "Genetic loss",
        "Breast cancer with genetic and inhibitor evidence",
    ),
    "POU4F1": ("42492831", "Genetic loss", "Breast cancer mouse and organoid models"),
    "ZDHHC20": ("43134358", "Genetic loss", "Mouse tumors under checkpoint therapy"),
    "TREX1": (
        "38489753",
        "Genetic loss",
        "Deficiency combined with T cell checkpoint therapy",
    ),
    "SKP2": (
        "39582087",
        "Inhibition",
        "Orthotopic tumor inhibition; not necessarily genetic",
    ),
    "SENP3": (
        "39755756",
        "Inhibition",
        "HCC mouse checkpoint combination; liver effects possible",
    ),
    "AHR": (
        "41203070",
        "Inhibition",
        "Pancreatic cancer study; not tumor-specific delivery",
    ),
    "BCL9": ("41249197", "Inhibition", "Peptide in mouse liver tumors"),
    "ATF4": ("42208982", "Inhibition", "Oral cancer mouse models, perturbation study"),
    "PHGDH": (
        "42624032",
        "Inhibition",
        "CRC combination; genetic evidence on intermediate readouts",
    ),
    "NSUN2": ("42706582", "Inhibition", "Lung tumor targeted inhibitor"),
}


def history():
    hpath = tr.ROOT / "data_raw/crispr_lockbox_r3/hgnc_complete_set.txt"
    h = pd.read_csv(
        hpath,
        sep="\t",
        usecols=["symbol", "alias_symbol", "prev_symbol"],
        keep_default_na=False,
    ).set_index("symbol")
    rows = []
    for gene in PRECLINICAL:
        aliases = sorted(
            {
                gene,
                *h.loc[gene, "alias_symbol"].split("|"),
                *h.loc[gene, "prev_symbol"].split("|"),
            }
            - {""}
        )
        term = (
            "("
            + " OR ".join('"' + a + '"[tiab]' for a in aliases)
            + ') AND ("immunotherapy"[tiab] OR "anti-tumor immunity"[tiab] OR "antitumor immunity"[tiab] OR "immune checkpoint"[tiab] OR PD1[tiab] OR "PD-1"[tiab] OR "PD-L1"[tiab] OR "PDL1"[tiab] OR "immune evasion"[tiab]) AND ("tumor"[tiab] OR "tumour"[tiab] OR "cancer"[tiab] OR "carcinoma"[tiab] OR "melanoma"[tiab]) AND 1900/01/01:2023/12/31[dp]'
        )
        tag = "prior_" + gene + "_" + hashlib.sha256(term.encode()).hexdigest()[:8]
        res = tr.fetch(
            pub.BASE + "esearch.fcgi",
            dict(db="pubmed", term=term, retmax=10, retmode="json"),
            tag,
        )["esearchresult"]
        warn = str(res.get("warninglist", {}))
        rows.append(
            dict(
                gene=gene,
                aliases="|".join(aliases),
                prior_hits=int(res["count"]),
                prior_pmids_sample="|".join(res["idlist"]),
                warnings=warn,
                prior_query=term,
            )
        )
        print(gene, res["count"], warn[:110], flush=True)
    pd.DataFrame(rows).to_csv(tr.OUT / "preclinical_prior_search.csv", index=False)


if __name__ == "__main__":
    history()
