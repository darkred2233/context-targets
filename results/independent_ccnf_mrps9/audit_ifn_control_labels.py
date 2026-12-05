"""Identify the two IFN control count columns from four archive FASTQs, blind to the target genes."""

import gzip
import hashlib
import itertools
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests


HERE = Path(__file__).resolve().parent
RAW = HERE / "raw_metadata/ifn_fastq"
COLUMNS = ["CRC_9_Ctrl_IFNg_A", "CRC_9_Ctrl_IFNg_B"]
RUNS = ["ERR14879328", "ERR14879341", "ERR14879329", "ERR14879342"]
FASTQ_API = "https://trace.ncbi.nlm.nih.gov/Traces/sra-reads-be/fastq?acc="


def download(run):
    dest = RAW / (run + ".fastq.gz")
    if not dest.exists():
        part = dest.with_suffix(".part")
        with requests.get(FASTQ_API + run, stream=True, timeout=(20, 120)) as response:
            response.raise_for_status()
            with part.open("wb") as f:
                for block in response.iter_content(1024 * 1024):
                    f.write(block)
        part.replace(dest)
    with dest.open("rb") as f:
        checksum = hashlib.file_digest(f, "sha256").hexdigest()
    return checksum


def count_job(job):
    run, seq_set = job
    counts = Counter()
    n = 0
    with gzip.open(RAW / (run + ".fastq.gz"), "rb") as f:
        first_header = f.readline()
        if not first_header.startswith(b"@" + run.encode() + b".1 "):
            raise ValueError(f"Unexpected archive FASTQ identifier for {run}: {first_header}")
        # All single-end spots have 19 bases. Iterating through EOF checks the gzip CRC.
        for line in itertools.islice(f, 0, None, 4):
            n += 1
            key = line.rstrip()
            if key in seq_set:
                counts[key] += 1
    return counts, n


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(HERE / "raw_metadata/ERP171215_runs.tsv", sep="\t").set_index("run_accession")
    selected = manifest[manifest.sample_title.isin(COLUMNS)]
    assert set(selected.index) == set(RUNS) and selected.groupby("sample_title").size().eq(2).all()
    # Read the unmodified publisher workbook. A corrected analysis matrix would
    # reproduce the correction here and conceal the original label disagreement.
    source = pd.read_excel(HERE / "raw/mmc8.xlsx", usecols=["sgRNA", "gene", *COLUMNS],
                           dtype={"sgRNA": str}).rename(columns={"sgRNA": "guide"})
    published_qc = pd.read_excel(HERE / "raw/mmc2.xlsx").set_index("Samples")["Reads Mapped to Guides"]
    s7_totals = source[COLUMNS].sum()
    annot = pd.read_csv(HERE / "raw/MinLibCas9.csv.gz", usecols=["WGE_ID", "WGE_Sequence"], dtype=str)
    annot["guide"] = annot.WGE_ID.str.replace(r"\.0$", "", regex=True)
    # MinLib uses 19-mer inserts. Target sequences in WGE include the first protospacer base
    # and a three-base PAM. Library controls are already supplied as 19-mers.
    lengths = annot.WGE_Sequence.str.len()
    assert set(lengths.unique()) == {19, 23}
    annot["sequence"] = annot.WGE_Sequence.where(lengths == 19, annot.WGE_Sequence.str.slice(1, 20))
    unique = annot[~annot.sequence.duplicated(keep=False) & ~annot.guide.duplicated(keep=False)]
    panel = source[~source.gene.str.upper().isin(["CCNF", "MRPS9"])].merge(
        unique[["guide", "sequence"]], on="guide", validate="one_to_one"
    )
    assert len(panel) >= 37000
    seq = panel.sequence.str.encode("ascii")
    with ThreadPoolExecutor(max_workers=4) as pool:
        sums = dict(zip(RUNS, pool.map(download, RUNS)))
    with ProcessPoolExecutor(max_workers=4) as pool:
        results = dict(zip(RUNS, pool.map(count_job, [(r, set(seq)) for r in RUNS])))
    rows = []
    for sample, runs in selected.groupby("sample_title"):
        all_vectors = {}
        for run in runs.index:
            counts, total = results[run]
            assert total == int(manifest.at[run, "read_count"]), (run, total)
            all_vectors[run] = seq.map(counts).to_numpy(dtype=int)
        all_vectors["pooled"] = np.sum(list(all_vectors.values()), axis=0)
        for run, vec in all_vectors.items():
            expected = runs.read_count.sum() if run == "pooled" else runs.at[run, "read_count"]
            row = {"ena_sample": sample, "sample_accession": runs.sample_accession.iloc[0],
                   "run": run, "spots": expected, "mapped_fingerprint_reads": vec.sum(),
                   "unique_nontargetgene_guides_compared": len(vec),
                   "source_url": "|".join(FASTQ_API + r for r in runs.index) if run == "pooled" else FASTQ_API + run,
                   "fastq_sha256": "" if run == "pooled" else sums[run],
                   "s1_mapped_reads_for_ena_label": published_qc[sample],
                   "s7_total_A": s7_totals[COLUMNS[0]], "s7_total_B": s7_totals[COLUMNS[1]]}
            for c in COLUMNS:
                letter = c[-1]
                ref = panel[c].to_numpy()
                row["log1p_pearson_to_S7_" + letter] = np.corrcoef(np.log1p(vec), np.log1p(ref))[0, 1]
                # Direct integer agreement only applicable after collapsing both sequencing runs.
                if run == "pooled":
                    row["identical_guide_counts_to_S7_" + letter] = (vec == ref).sum()
                    row["abs_count_difference_sum_to_S7_" + letter] = np.abs(vec - ref).sum()
            row["closest_S7_column"] = max(COLUMNS, key=lambda c: row["log1p_pearson_to_S7_" + c[-1]])
            rows.append(row)
    pd.DataFrame(rows).to_csv(HERE / "ifn_control_label_audit.csv", index=False, encoding="utf-8-sig")


if __name__ == "__main__":
    main()
