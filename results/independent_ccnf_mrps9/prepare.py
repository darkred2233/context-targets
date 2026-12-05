"""Rebuild the CRC-9 count matrix, sample sheet, and independent author-score check."""
import argparse
import ast
import csv
import gzip
import hashlib
import io
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import requests
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "raw"
INPUTS = ROOT / "inputs"
FILES = {
    2: ("S1", "ad4be1f12890237f2f89a02984c1467fff558703a382dc4b16c2c03460f3ceb1"),
    3: ("S2", "87582d788e39adfcc372e11afd9ee99e36d81f19d0dd090987d30cba7d8a0ed6"),
    7: ("S6", "e1465875e3e4c4a6115b20de287e1241129ba07ceaf81920ee7d79b7e872524e"),
    8: ("S7", "a6cdf9f33b8177011e9388eceb8dc1ee44ec49c88db782a8af4dce0f9fe7479b"),
}
PLASMID = "plasmid_minlib_v1.sample"
BASELINE = "CRC_9_T0_D14"
COMPARISONS = {
    "IFN": ("CRC_9_Ctrl_IFNg_", "CRC_9_IFNg_"),
    "TNF": ("CRC_9_CTRL_TNFa_", "CRC_9_TNFa_"),
    "Tcell": ("CRC_9_Ctrl_TCells_", "CRC_9_TCells_"),
}
IFN_CONTROL_CROSSWALK = {"CRC_9_Ctrl_IFNg_A": "CRC_9_Ctrl_IFNg_B",
                         "CRC_9_Ctrl_IFNg_B": "CRC_9_Ctrl_IFNg_A"}
def csv_out(p, rows):
    rows = list(rows)
    with p.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys())
        w.writeheader()
        w.writerows(rows)

def file_sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def library_map():
    name = "MinLibCas9.csv.gz"
    url = "https://raw.githubusercontent.com/EmanuelGoncalves/crispy/v1.5/notebooks/minlib/libraries/" + name
    path = RAW / name
    if not path.exists():
        r = requests.get(url, timeout=(20, 90))
        r.raise_for_status()
        path.write_bytes(r.content)
    if file_sha(path) != "fc5fd4604c509c675d3422a83f9706caab2030ef48d51be242a9ad76c468a70c":
        raise ValueError("MinLibCas9 v1.5 checksum mismatch")
    result = {}
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            key = row["WGE_ID"].removesuffix(".0")
            assert key and key not in result
            result[key] = row
    return result

def obtain(i):
    table, expected = FILES[i]
    name = f"mmc{i}.xlsx"
    path = RAW / name
    urls = [f"https://ars.els-cdn.com/content/image/1-s2.0-S266637912500638X-{name}",
            f"https://pmc-oa-opendata.s3.amazonaws.com/PMC12866162.1/{name}"]
    if not path.is_file():
        part = path.with_suffix(".part")
        for url in urls:
            try:
                with requests.get(url, stream=True, timeout=(20, 120)) as r:
                    r.raise_for_status()
                    with part.open("wb") as f:
                        for chunk in r.iter_content(1024 * 1024):
                            f.write(chunk)
                if file_sha(part) != expected:
                    raise ValueError("Downloaded workbook differs from the pinned release")
                part.replace(path)
                break
            except (ValueError, OSError, requests.RequestException) as exc:
                part.unlink(missing_ok=True)
                print(f"{url}: {exc}", file=sys.stderr)
    if not path.exists() or file_sha(path) != expected:
        raise ValueError(f"Missing or changed workbook: {path}")
    return dict(file=name, table=table, bytes=path.stat().st_size, sha256=expected,
                publisher_url=urls[0], archive_url=urls[1])

def samples(headers):
    ena = defaultdict(list)
    runs = ROOT / "raw_metadata" / "ERP171215_runs.tsv"
    with runs.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ena[row["sample_title"]].append(row)
    assert len(ena) == 17 and sum(map(len, ena.values())) == 42
    names = [s for s in headers if s == PLASMID or s in ena]
    assert len(names) == len(set(names)) == 18 and set(ena) == set(names) - {PLASMID}
    rows = []
    for s in names:
        control = rep = exposure = batch = ""
        if s == PLASMID:
            group, env, stage = "Plasmid", "plasmid", 0
            elapsed = "library reference; no cell culture"
        elif s == BASELINE:
            group, env, stage = "Baseline", "baseline", 0
            elapsed = "T0 D14, before selection"
        else:
            env = next(env for env, prefixes in COMPARISONS.items() if s.startswith(prefixes))
            cp, tp = COMPARISONS[env]
            group = "CTRL" if s.startswith(cp) else env
            suffix = s.rsplit("_", 1)[1]
            rep, stage = suffix[0], (2 if suffix.endswith("1") else 1)
            control = cp + suffix if group != "CTRL" else ""
            assert control == "" or control in names
            if env == "Tcell":
                elapsed = "72 h per exposure then outgrowth; exact harvest day per sample unavailable"
                exposure = "autologous T cells" if group == env else "no T cells, same round"
            else:
                elapsed = "9-10 days; exact day per sample unavailable"
                exposure = (env + " alone") if group == env else "unstimulated, same screen"
            batch = env + " " + rep + "; paired only within screen"
        # The SRA read fingerprints identify which archived DNA sample generated each
        # S7 column. S2 and the primary contrasts use the authors' published pair names.
        ena_title = IFN_CONTROL_CROSSWALK.get(s, s)
        runs_here = sorted(ena[ena_title], key=lambda r: r["run_accession"])
        rows.append(dict(sample=s, group=group, environment=env, round=stage,
                         replicate=rep, control_sample=control, batch=batch,
                         model=("human CRC-9 organoid (one patient)" if s != PLASMID else "MinLibCas9 plasmid"),
                         treatment=exposure, time=elapsed,
                         medium=("nicotinamide-depleted tumoroid medium" if stage else ""),
                         unit="mapped guide reads, author sample column",
                         ena_study=("ERP171215 / PRJEB88076" if runs_here else ""),
                         ena_sample_title=(ena_title if runs_here else ""),
                         identity_basis=("37,718 noncandidate guide counts exactly match alternate ENA label; S2 uses S7 pairing"
                                         if s in IFN_CONTROL_CROSSWALK else
                                         "identical archive and S7 title" if runs_here else "shared reference, outside project"),
                         accession="|".join(sorted({r.get("sample_accession","") for r in runs_here})),
                         run_count=len(runs_here), runs="|".join(r["run_accession"] for r in runs_here)))
    csv_out(ROOT / "samples.csv", rows)
    return names

def counts():
    mapping = library_map()
    mapping_audit = []
    w = load_workbook(RAW / "mmc8.xlsx", read_only=True, data_only=True)
    tab = w["Supplemental_Table_S7"]
    it = tab.values
    header = list(next(it))
    names = samples(header)
    cols = [header.index(s) for s in names]
    assert header[1:3] == ["sgRNA", "gene"]
    seen = set()
    totals = Counter()
    zeros = Counter()
    # mtime=0 makes byte-identical gzip on repeat runs.
    with (INPUTS / "guide_counts.tsv.gz").open("wb") as dest, \
         gzip.GzipFile(filename="", mode="wb", fileobj=dest, mtime=0) as gz, \
         io.TextIOWrapper(gz, newline="", encoding="utf-8") as out:
        wr = csv.writer(out, delimiter="\t", lineterminator="\n")
        wr.writerow(["guide", "gene", *names])
        for row in it:
            guide, gene = row[1:3]
            guide = str(guide)
            assert guide in mapping and gene is not None and guide not in seen
            seen.add(guide)
            annot = mapping[guide]
            if re.fullmatch(r"CTRL[0-9]+", guide):
                assert guide == gene
                clean_gene, matches, reason = gene, None, "non-targeting control"
            else:
                matches = ast.literal_eval(annot["Off_Target"]).get(0, 0)
                verified = annot["WGE_MatchComment"] in {"seq_match","seq_location_match"}
                clean_gene = annot["Approved_Symbol"] if matches == 1 and verified else ""
                reason = "unique GRCh38 perfect match" if clean_gene else "excluded: multiple or ambiguous reference alignment"
            mapping_audit.append(dict(guide=guide, gene_s7=gene, gene_reference=annot["Approved_Symbol"],
                                      exact_matches=matches, mapping_comment=annot["WGE_MatchComment"],
                                      analysis_gene=clean_gene, decision=reason))
            vals = [row[j] for j in cols]
            assert all(isinstance(v, int) and v >= 0 for v in vals)
            wr.writerow([guide, clean_gene, *vals])
            totals.update(dict(zip(names, vals)))
            zeros.update(n for n,v in zip(names, vals) if v == 0)
    w.close()
    assert len(seen) == 37722 and seen == set(mapping)
    csv_out(INPUTS / "guide_mapping.csv", mapping_audit)
    w = load_workbook(RAW / "mmc2.xlsx", read_only=True, data_only=True)
    qc = [r for r in list(w.active.values)[1:] if r[0] == "Organoids"]
    assert len(qc) == 17
    rows = []
    for _,s,total,ng,az,pz,al,pl in qc:
        # S1 gives run averages for guide dropout. Its mapped depth is the sample sum.
        rows.append(dict(sample=s, s7_mapped_reads=totals[s], s1_mapped_reads=total,
                         total_depth_difference=totals[s]-total, s7_guides=len(seen),
                         s1_guides=ng, s7_zero_guides=zeros[s], s1_mean_zero_guides_per_run=az))
        # These two labels are transposed between the released S1 and S7.
        other = IFN_CONTROL_CROSSWALK.get(s, s)
        rows[-1]["s7_name_matching_s1_depth"] = other
        assert total == totals[other] and ng == len(seen)
    w.close()
    csv_out(ROOT / "counts_vs_publisher_qc.csv", rows)

def author_scores():
    # S2 calls the effect 'Ctrl_vs_treatment' but positive LFC is enrichment in treatment.
    w = load_workbook(RAW / "mmc3.xlsx", read_only=True, data_only=True)
    it = w.active.values
    header = list(next(it))
    idx = []
    for env, (cp,tp) in COMPARISONS.items():
        for rnd in ([1,2] if env == "Tcell" else [1]):
            suffix = "1" if rnd == 2 else ""
            for rep in ["A","B","A_B"]:
                code = "_".join(c+suffix for c in rep.split("_"))
                prefix = cp + code + "_vs_" + tp + code
                idx.append((env,rnd,rep,prefix,[header.index(prefix+k) for k in ["_lfc","_Pval","_fdr"]]))
    rows = []
    for row in it:
        gene = row[header.index("gene")]
        if gene not in {"CCNF","MRPS9","IFNGR1","IFNGR2","TNFRSF1A"}:
            continue
        for env,rnd,rep,prefix,cols in idx:
            lfc,pval,fdr = [row[i] for i in cols]
            rows.append(dict(gene=gene, environment=env, round=rnd, replicate=rep,
                             column_prefix=prefix, author_lfc=lfc, author_p=pval, author_fdr=fdr,
                             scope="author MAGeCK; cross-check only"))
    w.close()
    assert len(rows) == 5 * 12
    csv_out(ROOT / "author_crosscheck.csv",rows)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=["download","counts","authors","all"], default="all", nargs="?")
    step = parser.parse_args().step
    RAW.mkdir(exist_ok=True)
    INPUTS.mkdir(exist_ok=True)
    csv_out(ROOT / "raw_workbooks.csv", (obtain(i) for i in FILES))
    if step in {"counts","all"}: counts()
    if step in {"authors","all"}: author_scores()

