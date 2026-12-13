"""Literature screen on fixed candidate list. A failed search never means zero."""

import time
import requests
from importlib import import_module
import pandas as pd
from concurrent.futures import ThreadPoolExecutor

r = import_module("30_r4_discover")
p = r.OUT / "pubmed.csv"
h = (
    pd.read_csv(
        r.ROOT / "data_raw/crispr_lockbox_r3/hgnc_complete_set.txt",
        sep="\t",
        usecols=["symbol", "alias_symbol", "prev_symbol"],
    )
    .set_index("symbol")
    .fillna("")
)


def search(g):
    names = [g]
    if g in h.index:
        for s in h.loc[g]:
            names.extend(k for k in s.split("|") if len(k) > 2)
    q = (
        "("
        + " OR ".join(f'"{k}"[tiab]' for k in dict.fromkeys(names))
        + ') AND (immunotherapy[tiab] OR "immune checkpoint"[tiab] OR "antitumor immunity"[tiab] OR "anti-tumor immunity"[tiab] OR "CAR T"[tiab]) AND ("1900"[dp] : "2026/12/12"[dp])'
    )
    for i in range(4):
        time.sleep(0.85 + i)
        try:
            u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            resp = requests.get(
                u,
                params=dict(db="pubmed", term=q, retmode="json", retmax=10),
                timeout=14,
            )
            resp.raise_for_status()
            d = resp.json()["esearchresult"]
            return dict(
                gene=g,
                query=q,
                count=int(d["count"]),
                pmids="|".join(d["idlist"]),
                status="ok",
            )
        except Exception as ex:
            err = type(ex).__name__
    return dict(gene=g, query=q, count=None, pmids="", status=err)


if __name__ == "__main__":
    genes = sorted(
        set(pd.read_csv(r.OUT / "discover.csv", nrows=50).gene) | set(r.NAMED[:18])
    )
    old = pd.read_csv(p).query('status=="ok"').to_dict("records") if p.exists() else []
    with ThreadPoolExecutor(2) as e:
        for row in e.map(search, sorted(set(genes) - {x["gene"] for x in old})):
            old.append(row)
            pd.DataFrame(old).sort_values("gene").to_csv(p, index=False)
            print(row["gene"], row["status"], flush=True)
