"""Build frozen R2 co-essentiality priors from DepMap and optionally CORUM."""
import argparse
import hashlib
import json

import numpy as np
import pandas as pd
from scipy import linalg, sparse
from threadpoolctl import threadpool_limits

from immune_audit_common import ROOT

RAW = ROOT / "data_raw/crispr_depmap/CRISPRGeneEffect_26Q3.csv"
DIR = ROOT / "data_processed/layer1_crispr"
SCREEN = DIR / "immune_screens_zscore_matrix.parquet"
CORUM = ROOT / "data_raw/reference/corum_human.txt"
OUT = ROOT / "results/tables/r2_coeb"
ETA = .05
K_VALUES = (10, 15, 30)
R_VALUES = (.10, .15, .20)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def depmap():
    dm = pd.read_csv(RAW, index_col=0)
    dm.columns = dm.columns.str.split(" (", regex=False).str[0].str.strip().str.upper()
    groups = dm.T.groupby(level=0)
    # Match the established inclusion rule and average duplicates for the graph.
    med = groups.median().median(axis=1)
    screen = pd.read_parquet(SCREEN, columns=[])
    genes = med[med.gt(-.6)].index.intersection(screen.index)
    matrix = groups.mean().loc[genes].T.to_numpy()
    matrix -= np.nanmean(matrix, axis=0)
    np.nan_to_num(matrix, copy=False)
    sd = matrix.std(axis=0)
    matrix /= np.where(sd > 0, sd, 1)
    return genes, matrix


def neighbors(matrix):
    norm = np.linalg.norm(matrix, axis=0)
    u = np.ascontiguousarray((matrix / np.where(norm > 0, norm, 1)).T)
    count = len(u)
    k = max(K_VALUES)
    assert count > k
    ids = np.empty((count, k), dtype=np.int32)
    values = np.empty((count, k))
    for start in range(0, count, 256):
        block = u[start:start+256] @ u.T
        block[np.arange(len(block)), start + np.arange(len(block))] = -np.inf
        top = np.argpartition(block, -k, axis=1)[:, -k:]
        similarity = np.take_along_axis(block, top, axis=1)
        order = np.lexsort((top, -similarity), axis=1)
        ids[start:start+len(block)] = np.take_along_axis(top, order, axis=1)
        values[start:start+len(block)] = np.take_along_axis(similarity, order, axis=1)
    return ids, values


def normalize(graph):
    total = np.asarray(graph.sum(axis=1)).ravel()
    return (sparse.diags(np.divide(1, total, out=np.zeros_like(total), where=total > 0)) @ graph).tocsr()


def from_neighbors(ids, values, k, threshold):
    rows, ranks = np.where(values[:, :k] >= threshold)
    return normalize(sparse.csr_matrix((values[rows, ranks] ** 2, (rows, ids[rows, ranks])),
                                       shape=(len(ids), len(ids))))


def corum_graph(genes):
    table = pd.read_csv(CORUM, sep="\t", encoding="utf-8-sig")
    # CORUM releases differ in capitalization and the delimiters between column name words.
    sym = next(c for c in table if "subunit" in c.lower() and "gene name" in c.lower().replace("_", " "))
    index = {g: i for i, g in enumerate(genes)}
    row, col, weights = [], [], []
    for symbols in table[sym].dropna():
        ids = sorted({index[g.strip().upper()] for g in str(symbols).split(";")
                      if g.strip().upper() in index})
        if len(ids) < 2:
            continue
        i, j = np.array(np.meshgrid(ids, ids)).reshape(2, -1)
        keep = i != j
        row.extend(i[keep])
        col.extend(j[keep])
        weights.extend(np.full(keep.sum(), 1/(len(ids)-1)))
    graph = sparse.csr_matrix((weights, (row, col)), shape=(len(genes), len(genes)))
    assert graph.nnz > 0, "No CORUM human complex members mapped to eligible genes"
    return normalize(graph)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    genes, matrix = depmap()
    cov = (1-ETA) * (matrix @ matrix.T / len(genes)) + ETA * np.eye(len(matrix))
    eig, vectors = linalg.eigh(cov)
    assert eig.min() > 0
    white = (vectors * eig**-.5) @ (vectors.T @ matrix)
    ids, values = neighbors(white)
    graphs = {f"gls_k{k}_r{int(r*100)}": from_neighbors(ids, values, k, r)
              for k in K_VALUES for r in R_VALUES}
    graphs["raw_k15_r15"] = from_neighbors(*neighbors(matrix), 15, .15)
    graphs["corum"] = corum_graph(genes)
    primary = graphs["gls_k15_r15"]
    sparse.save_npz(DIR / "depmap_coessential_w_k15.npz", primary)
    for name, graph in graphs.items():
        assert not graph.diagonal().any()
        sums = np.asarray(graph.sum(axis=1)).ravel()
        np.testing.assert_allclose(sums, np.where(graph.getnnz(axis=1) > 0, 1, 0))
        sparse.save_npz(DIR / f"r2_{name}.npz", graph)
    pd.Series(genes, name="gene").to_csv(DIR / "r2_graph_genes.csv", index=False)
    qc = []
    for gene in ("B2M", "IFNGR1", "PIGS", "FADD", "PTPN2"):
        i = genes.get_loc(gene)
        degree = int((values[i, :15] >= .15).sum())
        for j in range(min(5, degree)):
            peer = ids[i, j]
            qc.append(dict(gene=gene, rank=j+1, neighbor=genes[peer], whitened_cosine=values[i,j],
                           weight=primary[i, peer], degree=degree))
        if degree == 0:
            qc.append(dict(gene=gene, degree=0))
    pd.DataFrame(qc).to_csv(OUT / "r2_graph_qc.csv", index=False)
    pd.DataFrame([dict(graph=name, n_genes=len(genes), edges=g.nnz,
                       isolates=int((g.getnnz(axis=1) == 0).sum())) for name,g in graphs.items()]).to_csv(
                           OUT / "r2_graph_summary.csv", index=False)
    stamp = dict(n_cells=len(matrix), n_genes=len(genes), eta=ETA,
                 depmap_sha256=sha(RAW), corum_sha256=sha(CORUM), screens_sha256=sha(SCREEN))
    (OUT / "r2_graph_inputs.json").write_text(json.dumps(stamp, indent=2)+"\n", encoding="utf-8")
    print(stamp, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=6)
    with threadpool_limits(limits=parser.parse_args().threads, user_api="blas"):
        main()
