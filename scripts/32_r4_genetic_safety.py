"""R4 retrospective IEI enrichment and conservative external TSG annotations.
No clinical toxicity labels, individual patient phenotypes or experiments are generated.
"""

from collections import Counter, defaultdict
import hashlib
import re
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import requests
from scipy.stats import contingency, fisher_exact
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data_raw/r4_safety"
TABLES = ROOT / "results/tables"
OUT = TABLES / "r4/iei"
M1 = TABLES / "module1/m1_context_scorecard_master.csv"
T1 = TABLES / "r3_translational/t1b_deployment_gates_master.csv"
OLD = ROOT / "data_raw/reference/io_target_benchmark_v1.csv"
IUIS = RAW / "PMC12829761.1.xml"
ONCO = RAW / "oncokb_cancer_genes.tsv"
HGNC = ROOT / "data_raw/crispr_lockbox_r3/hgnc_complete_set.txt"
PINNED = {
    ONCO: (
        "https://www.oncokb.org/api/v1/utils/cancerGeneList.txt",
        "1ebad9c9f4d60dac844014e3ff8e8e1374e8b6ccf47f45b37698cf5a33aab0f4",
    ),
    IUIS: (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12829761.1/PMC12829761.1.xml",
        "31914cf75a00b26570fe0e29f89f9a77b99c44f126689177ed345ddd57010cb5",
    ),
    HGNC: (
        "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
        "806c55f9a3527fe220c9d99846677181534529f1231c76e97c015eaa51b96eed",
    ),
}


def source_check():
    sources = []
    for path in [*PINNED, M1, T1, OLD]:
        url, expected = PINNED.get(path, ("", ""))
        if not path.exists() and url:
            r = requests.get(url, timeout=45)
            r.raise_for_status()
            if hashlib.sha256(r.content).hexdigest() != expected:
                raise ValueError(
                    f"Remote snapshot changed for {path.name}; use archived bytes"
                )
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as f:
                f.write(r.content)
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if expected and expected != actual:
            raise ValueError(f"Fingerprint mismatch for {path.name}")
        sources.append(
            dict(path=path.relative_to(ROOT).as_posix(), url=url, sha256=actual)
        )
    pd.DataFrame(sources).to_csv(OUT / "sources.csv", index=False)


def tumor_suppressors():
    x = pd.read_csv(ONCO, sep="\t")
    rows = (
        x.loc[
            x["Gene Type"].isin(["TSG", "ONCOGENE_AND_TSG"]),
            ["Hugo Symbol", "Gene Type"],
        ]
        .rename(columns={"Hugo Symbol": "gene", "Gene Type": "role"})
        .sort_values("gene")
    )
    if not rows.gene.is_unique or rows.gene.isna().any():
        raise ValueError("Duplicate or missing OncoKB symbol")
    rows["source"] = PINNED[ONCO][0]
    rows["snapshot_date"] = "2026-12-12"
    rows["year"] = (
        2026  # Snapshot year only, not first clinical or mechanistic evidence.
    )
    path = OUT.parent / "tsg.csv"
    if (
        not path.exists()
        or rows.to_csv(index=False).splitlines()
        != path.read_text(encoding="utf8").splitlines()
    ):
        rows.to_csv(path, index=False)
    print(
        "OncoKB annotations", len(rows), "/", len(x), rows.role.value_counts().to_dict()
    )


def official_tables():
    # Preserve merged cells in the IUIS JATS tables and omit spanned section headings.
    doc = ET.parse(IUIS)
    for no in [1, 2]:
        table = doc.find(f".//table-wrap[@id='tbl{no}']/table")
        fields = ["".join(c.itertext()).strip() for c in table.findall("thead/tr/th")]
        if (
            fields[:3] != ["Disease", "Genetic defect", "Inheritance"]
            or len(fields) != 8
        ):
            raise ValueError("Unexpected IUIS schema")
        through = defaultdict(dict)
        for i, tr in enumerate(table.findall("tbody/tr")):
            values = through.pop(i, {})
            cells = tr.findall("td")
            for td in cells:
                c = next(k for k in range(8) if k not in values)
                v = " ".join("".join(td.itertext()).split())
                for j in range(c, c + int(td.get("colspan", "1"))):
                    values[j] = v
                    for r in range(i + 1, i + int(td.get("rowspan", "1"))):
                        through[r][j] = v
            if set(values) != set(range(8)):
                raise ValueError(f"IUIS {no}, row {i}: malformed spans")
            if cells[0].get("colspan") != "8":
                yield no, values[0], values[1], values[2]


def mapper():
    h = pd.read_csv(
        HGNC,
        sep="\t",
        usecols=["symbol", "status", "prev_symbol", "alias_symbol"],
        keep_default_na=False,
    )
    h = h[h.status.eq("Approved")]
    approved = set(h.symbol)
    synonyms = defaultdict(set)
    for r in h.itertuples():
        for synonym in (r.prev_symbol + "|" + r.alias_symbol).split("|"):
            if synonym:
                synonyms[synonym].add(r.symbol)

    def canonical(name):
        if name in approved:
            return name
        previous = synonyms.get(name, set())
        if len(previous) == 1:
            return next(iter(previous))
        return None

    return canonical


def reference_sets(canonical):
    groups = defaultdict(set)
    events = Counter()
    for no, disease, defect, inheritance in official_tables():
        events[no, "disease_rows"] += 1
        if defect in {"Unknown", "11q23del", "Del10p13-p14"} or defect.startswith(
            "Large deletion"
        ):
            events[no, "unknown_or_region"] += 1
            continue
        raw = defect.split(" p.")[0]
        gene = canonical(raw)
        if not gene:
            raise ValueError(f"Unresolved IUIS {no} symbol")
        events[no, "single_gene_rows"] += 1
        events[no, "alias_rows"] += raw != gene
        groups["T1_T2"].add(gene)
        groups[f"T{no}"].add(gene)
        note = f"{disease} {inheritance}"
        if re.search(
            r"\bGOF\b|gain.of.function|activat(?:ing|ed)|neomorph|multimorph|dominant negative|\bDN\b",
            note,
            re.I,
        ):
            continue
        if re.search(r"\bLOF\b|loss.of.function", note, re.I):
            groups["explicit_LOF"].add(gene)
        if re.match(r"^(?:AR|XL)\b", inheritance):
            groups["AR_or_XL_proxy"].add(gene)
    for no in [1, 2]:
        events[no, "unique_genes"] = len(groups[f"T{no}"])
    pd.Series(events, name="n").rename_axis(["table", "category"]).reset_index().to_csv(
        OUT / "mapping.csv", index=False
    )
    return groups


def cohort(path, canonical, field):
    cols = ["Tcell_CRISPRi_Min", "Tcell_SuppressiveTME_Mean"]
    d = pd.read_csv(path, usecols=["gene", *cols, field])
    if not d.gene.is_unique:
        raise ValueError("Duplicate genes in screen")
    d["both"] = d[cols].notna().all(axis=1)
    d["observed"] = d[cols].notna().any(axis=1)
    d["flag"] = d[cols[0]].le(-2.5) | d[cols[1]].le(-1.8)
    archived = d[field].eq("Tcell_FriendlyFire") if field == "tcell_gate" else d[field]
    if not d.flag.equals(archived):
        raise ValueError("Frozen T-cell labels not reproduced")
    d["score"] = -d[cols].min(axis=1)
    d["symbol"] = d.gene.map(canonical)
    # Only use mapped labels once. Prefer exact approved symbols to old aliases.
    d["exact"] = d.symbol.eq(d.gene)
    d = d.dropna(subset=["symbol"]).sort_values("exact", ascending=False, kind="stable")
    d = d[d.exact | ~d.symbol.duplicated(keep=False)]
    if not d.symbol.is_unique:
        raise ValueError("Duplicate canonical symbols")
    return d


def assess(d, genes, reference, universe):
    label = d.symbol.isin(genes)
    a, b = int((d.flag & label).sum()), int((d.flag & ~label).sum())
    c, e = int((~d.flag & label).sum()), int((~d.flag & ~label).sum())
    row = dict(
        universe=universe,
        reference=reference,
        reference_size=len(genes),
        covered=a + c,
        n=len(d),
        flag_iei=a,
        flag_other=b,
        nonflag_iei=c,
        nonflag_other=e,
        status="estimated" if 0 < a + c < len(d) else "not_estimable",
    )
    if row["status"] != "estimated":
        return row
    x = [[a, b], [c, e]]
    odds = contingency.odds_ratio(x)
    ci = odds.confidence_interval()
    r1 = a / (a + b)
    r2 = c / (c + e)
    return dict(
        **row,
        flag_rate=r1,
        nonflag_rate=r2,
        fold=r1 / r2 if r2 else np.inf,
        conditional_or=odds.statistic,
        ci_lo=ci.low,
        ci_hi=ci.high,
        fisher_two_sided=fisher_exact(x, alternative="two-sided").pvalue,
        sensitivity=a / (a + c),
        specificity=e / (b + e),
        auc_binary=roc_auc_score(label, d.flag),
        auc_score=roc_auc_score(label, d.score),
    )


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    source_check()
    tumor_suppressors()
    canonical = mapper()
    ref = reference_sets(canonical)
    known = set(pd.read_csv(OLD).gene.map(canonical).dropna())
    m = cohort(M1, canonical, "is_Tcell_FriendlyFire")
    t = cohort(T1, canonical, "tcell_gate")
    primary = m[m.observed]
    deploy = t[t.observed]
    populations = dict(
        all_measured=primary,
        both_measured=m[m.both],
        deployment=deploy,
        deployment_both=t[t.both],
        without_T1b=primary[~primary.symbol.isin(known)],
        deployment_without_T1b=deploy[~deploy.symbol.isin(known)],
        exact_only=primary[primary.exact],
    )
    for no, d in [("module1", m), ("deployment", t)]:
        print(no, "mapped", len(d), "unmeasured", int((~d.observed).sum()))
    rows = []
    for universe, d in populations.items():
        for name, genes in ref.items():
            held = genes - known if universe.endswith("without_T1b") else genes
            rows.append(assess(d, held, name, universe))
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT / "enrichment.csv", index=False)
    print(
        summary[(summary.universe == "all_measured") | (summary.reference == "T1_T2")]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
