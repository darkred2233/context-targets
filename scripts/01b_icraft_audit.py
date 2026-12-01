"""Audit the public ICRAFT Download gene-summary catalogue and prespecified tumor contrasts."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import re
import gzip
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data_raw/crispr_immune/loso_expansion/ICRAFT"
OUT = ROOT / "results/tables/december_audit"
URL = "https://icraft.pku-genomics.org/icraft/download/"
# Match treatment and comparator from the portal. Altered backgrounds are recorded separately.
CTX = {}
for ids, ctx in [
    (
        "21 22 26 27 28 29 30 33 34 38 85 318 333 334 510 511 512 514 516 521",
        "CTL_Coculture",
    ),
    ("42 136 146 149 519", "CAR-T_Coculture"),
    ("44 45", "NK_Coculture"),
    ("125 428", "InVivo_WT_Immune"),
    ("123", "InVivo_ICB"),
    ("41", "TNF_supernatant_contrast"),
    ("141 276 277 278", "Bispecific_Tcell_Coculture"),
]:
    for i in ids.split():
        CTX["ICR" + i] = ctx
OLD = set(
    "36548402 35418687 36253520 36151395 32968282 33328249 39298484 35688159 31452512 31509742 34253920".split()
)
CTRL = re.compile(
    r"^(?:ICRAFTCONTROL|NON.?TARGET|NEG(?:ATIVE)?[_-]?(?:CTRL|CONTROL)|CTRL|CONTROL|INTERGENIC|SAFE[_-]|SGCTRL|NON[-_]?GENE|\d+$)",
    re.I,
)


def scores(path):
    d = pd.read_csv(path, sep="\t")
    gene = d.gene.astype("string").str.strip().str.upper()
    val = pd.to_numeric(d.neg_lfc, errors="coerce")
    if d.empty:
        return pd.Series(dtype=float)
    if "pos_lfc" in d:
        both = d[["pos_lfc", "neg_lfc"]].apply(pd.to_numeric, errors="coerce").dropna()
        if not np.allclose(both.iloc[:, 0], both.iloc[:, 1]):
            raise ValueError("discordant positive and negative LFC columns")
    return val.groupby(gene).median().dropna().loc[lambda s: ~s.index.str.match(CTRL)]


def fetch(row):
    r = row._asdict()
    sid = r["icraftId"]
    if r["cellCategory"] != "cancer":
        reason = "immune-side perturbation"
    elif str(r["pubmedId"]) in OLD:
        reason = "existing core publication or alias"
    elif sid not in CTX:
        reason = "ineligible scale, selection, or unmatched treatment/control"
    else:
        reason = ""
    res = dict(
        icraftId=sid, pmid=r["pubmedId"], context=CTX.get(sid, ""), reason=reason
    )
    if reason:
        return res
    path = RAW / (sid + ".tsv.gz")
    try:
        if not path.exists():
            response = requests.post(
                URL + "downloadGeneSummary",
                data={"studyName": r["studyName"]},
                timeout=45,
            )
            response.raise_for_status()
            if not response.content.startswith(b"gene\t"):
                raise ValueError("no tabular gene summary")
            path.write_bytes(gzip.compress(response.content, mtime=0))
        s = scores(path)
        z = (s - s.median()) / (1.4826 * (s - s.median()).abs().median())
        res.update(
            n=len(s),
            frac_neg=(s < 0).mean(),
            raw_min=s.min(),
            raw_max=s.max(),
            res_z=z.reindex(["B2M", "IFNGR1", "JAK1", "STAT1"]).median(),
            sens_z=z.reindex(["PTPN2", "TRAF2", "RNF31"]).median(),
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        )
        if len(s) < 15000:
            res["reason"] = "coverage"
        elif not 0.4 <= res["frac_neg"] <= 0.6:
            res["reason"] = "raw sign balance"
        elif CTX[sid] in ("TNF_supernatant_contrast", "Bispecific_Tcell_Coculture"):
            res["reason"] = "separate biological exposure"
        elif CTX[sid] == "CTL_Coculture" and (res["res_z"] <= 0 or res["sens_z"] >= 0):
            res["reason"] = "control direction discordance"
        elif (
            CTX[sid] == "CAR-T_Coculture"
            and not z.get("CD19" if sid != "ICR42" else "ERBB2", np.nan) > 0
        ):
            res["reason"] = "CAR target control discordance"
        else:
            res["reason"] = "admit"
    except Exception as exc:
        res["reason"] = "file unavailable: " + str(exc)
    return res


if __name__ == "__main__":
    RAW.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    for tab in ["getGeneSummary", "getPubMed"]:
        if not (RAW / (tab + ".csv")).exists():
            r = requests.post(URL + tab, data={"page": 1, "limit": 5}, timeout=30)
            r.raise_for_status()
            pd.DataFrame(r.json()["data"]).to_csv(RAW / (tab + ".csv"), index=False)
    frame = pd.read_csv(RAW / "getGeneSummary.csv", dtype={"pubmedId": str})
    with ThreadPoolExecutor(4) as pool:
        audit = pd.DataFrame(pool.map(fetch, frame.itertuples(index=False)))
    audit.to_csv(OUT / "icraft_qc.csv", index=False)
    print(
        audit[audit.context.ne("")].to_string(
            index=False,
            columns=[
                "icraftId",
                "pmid",
                "context",
                "reason",
                "n",
                "frac_neg",
                "res_z",
                "sens_z",
            ],
        )
    )
