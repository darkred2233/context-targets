"""Resolve the two IFN control labels against non-candidate gene profiles in S2."""
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import pearsonr, spearmanr

BASE = Path(__file__).resolve().parent
MASK = {"CCNF", "MRPS9"}
BATCHES = ("A", "B")


def published_effects():
    book = load_workbook(BASE / "raw/mmc3.xlsx", read_only=True, data_only=True)
    sheet = book.active.values
    header = list(next(sheet))
    gene_column = header.index("gene")
    columns = [
        header.index(f"CRC_9_Ctrl_IFNg_{batch}_vs_CRC_9_IFNg_{batch}_lfc")
        for batch in BATCHES
    ]
    records = []
    for row in sheet:
        gene = row[gene_column]
        if gene and str(gene).upper() not in MASK:
            records.append([gene, row[columns[0]], row[columns[1]]])
    book.close()
    scores = pd.DataFrame(records, columns=["gene", *BATCHES]).set_index("gene")
    if not scores.index.is_unique:
        raise ValueError("S2 has duplicate published gene labels")
    # The workbook also encodes missing comparisons as text (e.g. NA).
    return scores.apply(pd.to_numeric, errors="coerce")


def main():
    source = pd.read_csv(BASE / "inputs/guide_counts.tsv.gz", sep="\t")
    sample_columns = [f"CRC_9_{kind}{batch}" for kind in ("Ctrl_IFNg_", "IFNg_")
                      for batch in BATCHES]
    # Normalize by actual sample depth before hiding candidate reads.
    qc = pd.read_csv(BASE / "counts_vs_publisher_qc.csv").set_index("sample")
    depths = qc.loc[sample_columns, "s7_mapped_reads"]
    keep = source.gene.notna() & ~source.gene.str.upper().isin(MASK)
    keep &= ~source.gene.str.fullmatch(r"CTRL[0-9]+", na=False)
    source = source.loc[keep].set_index("guide")
    cpm = source[sample_columns].div(depths).mul(1e6)
    # Same control coverage universe for both possible assignments.
    covered = source[["CRC_9_Ctrl_IFNg_A", "CRC_9_Ctrl_IFNg_B"]].min(axis=1) > 0
    counts = cpm.loc[covered]
    genes = source.loc[covered, "gene"]
    scores = published_effects()
    records = []
    for batch, other in [("A", "B"), ("B", "A")]:
        treatment = counts[f"CRC_9_IFNg_{batch}"]
        effects = {}
        for label, ctrl in [("as_labeled_in_S7", batch), ("swap_S7_controls", other)]:
            control = counts[f"CRC_9_Ctrl_IFNg_{ctrl}"]
            ratio = (treatment + 1) / (control + 1)
            effects[label] = np.log2(ratio).groupby(genes).mean()
        common = pd.concat([scores[batch].rename("author"), *[v.rename(k) for k, v in effects.items()]], axis=1).dropna()
        for label in effects:
            published, observed = common["author"], common[label]
            error = observed - published
            records.append({"published_treatment": batch, "S7_control_assignment": label,
                            "S7_control_suffix": batch if label == "as_labeled_in_S7" else other,
                            "n_shared_genes": len(common), "spearman_r": spearmanr(published, observed).statistic,
                            "pearson_r": pearsonr(published, observed).statistic,
                            "median_abs_error_log2": error.abs().median(),
                            "mean_abs_error_log2": error.abs().mean(), "median_signed_error_log2": error.median()})
    result = pd.DataFrame(records)
    result.to_csv(BASE / "ifn_author_pairing_audit.csv", index=False, float_format="%.8g")
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
