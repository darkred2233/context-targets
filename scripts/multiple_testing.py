"""Multiple testing correction for patient-level analyses."""

import numpy as np


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaNs cleanly."""
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan, dtype=float)
    valid = np.isfinite(p)
    pv = p[valid]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, n + 1)
    fdr = np.minimum(1.0, pv * n / ranks)
    fdr_sorted = np.minimum.accumulate(fdr[order][::-1])[::-1]
    res = np.empty_like(fdr_sorted)
    res[order] = fdr_sorted
    out[valid] = res
    return out
