from importlib import import_module
import time
import requests
import xml.etree.ElementTree as ET
import pandas as pd
import hashlib

tr = import_module("31a_r4_trials")
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
QUERY = '("tumor-intrinsic"[Title] OR "tumor cell-intrinsic"[Title] OR "tumor-intrinsic"[Title/Abstract]) AND ("anti-PD-1"[Title/Abstract] OR "anti-PD-L1"[Title/Abstract] OR "checkpoint blockade"[Title/Abstract] OR "PD-1 blockade"[Title/Abstract]) AND ("mouse"[Title/Abstract] OR "mice"[Title/Abstract] OR "murine"[Title/Abstract] OR "syngeneic"[Title/Abstract]) AND 2024/01/01:2026/12/12[Date - Publication] NOT Review[pt]'


def get(ids):
    ordered = sorted(set(ids))
    items = []
    for i in range(0, len(ordered), 80):
        param = dict(db="pubmed", id=",".join(ordered[i : i + 80]), retmode="xml")
        tag = "pm_" + hashlib.sha256(param["id"].encode()).hexdigest()[:15]
        path = tr.CACHE / (tag + ".xml")
        if not path.exists():
            r = requests.get(BASE + "efetch.fcgi", params=param, timeout=40)
            r.raise_for_status()
            path.write_bytes(r.content)
            path.with_suffix(".url").write_text(r.url, encoding="utf-8")
            time.sleep(0.5)
        for a in ET.parse(path).getroot().findall("PubmedArticle"):
            pmid = a.findtext("MedlineCitation/PMID")
            article = a.find("MedlineCitation/Article")
            dates = [
                article.findtext("Journal/JournalIssue/PubDate/Year"),
                article.findtext("ArticleDate/Year"),
            ]
            dates += [
                date.findtext("Year")
                for date in a.findall("PubmedData/History/PubMedPubDate")
                if date.attrib.get("PubStatus") in ["epublish", "ppublish", "pubmed"]
            ]
            title = "".join(article.find("ArticleTitle").itertext())
            abstract = " ".join(
                "".join(v.itertext()) for v in article.findall("Abstract/AbstractText")
            )
            items.append(
                dict(
                    pmid=pmid,
                    year=min(int(v) for v in dates if v and v.isnumeric()),
                    title=title,
                    abstract=abstract,
                )
            )
    return pd.DataFrame(items)


def run():
    res = tr.fetch(
        BASE + "esearch.fcgi",
        dict(db="pubmed", term=QUERY, retmax=500, retmode="json"),
        "pm_candidates",
    )
    ids = res["esearchresult"]["idlist"]
    print(res["esearchresult"]["count"], len(ids), flush=True)
    old = tr.OLD.query("benchmark_group=='Pos-Preclinical'").pmid_or_nct.tolist()
    df = get(ids + old)
    df["legacy"] = df.pmid.isin(old)
    df.to_csv(tr.CACHE / "pm_candidates.csv", index=False)
    df.drop(columns="abstract").to_csv(tr.OUT / "preclinical_search.csv", index=False)
    print(df.loc[~df.legacy, ["pmid", "title"]].to_string(index=False))


if __name__ == "__main__":
    run()
