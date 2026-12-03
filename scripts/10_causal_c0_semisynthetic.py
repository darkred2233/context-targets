"""Real CM-025 baseline covariates, randomized simulated treatment, known RMST truth."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_config
from scipy.stats import spearmanr

from causal_learners import FEATURES, METHODS, crossfit
from causal_utils import SEED, blp_test

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/tables/causal"
HORIZON = 24
SCENARIOS = ["S1_null", "S2_linear_CD8", "S3_threshold", "S4_prognostic_predictive"]


def simulate(x, scenario, rng):
    w = rng.binomial(1, 0.5, len(x))
    prog = 0.3 * x[:, 4]
    if scenario == "S1_null":
        prog, loghr = 0.5 * x[:, 0] + 0.3 * x[:, 4], 0.0  # true null on RMST scale too
    elif scenario == "S3_threshold":
        loghr = -0.2 - 0.8 * ((x[:, 2] < -0.43) & (x[:, 1] > 0.43))
    else:
        if scenario == "S4_prognostic_predictive":
            prog = 0.5 * x[:, 0]
        loghr = -0.3 - 0.4 * x[:, 0]
    r0 = np.exp(prog) / 22
    r1 = r0 * np.exp(loghr)
    survival = rng.exponential(1 / np.where(w == 1, r1, r0))
    censoring = rng.uniform(12, 72, len(x))
    truth = -np.expm1(-HORIZON * r1) / r1 + np.expm1(-HORIZON * r0) / r0
    return (
        w,
        np.minimum(survival, censoring),
        (survival <= censoring).astype(int),
        truth,
    )


def replicate(x, scenario, rep, methods):
    seed = SEED + rep
    w, t, e, tau = simulate(x, scenario, np.random.default_rng(seed))
    preds, gamma, halves = crossfit(x, w, t, e, HORIZON, seed, methods)
    ev = halves[
        0
    ]  # independent half for inference. Both halves for out-of-fold prediction error.
    rows = []
    for m, pred in preds.items():
        blp = blp_test(gamma[ev], pred[ev]).iloc[1]
        rows.append(
            dict(
                scenario=scenario,
                rep=rep,
                learner=m,
                pehe=np.mean((pred - tau) ** 2) ** 0.5,
                ate_bias=(pred - tau).mean(),
                spearman_true=spearmanr(pred, tau).statistic
                if tau.std() > 1e-8
                else np.nan,
                blp_slope=blp.estimate,
                blp_sig=blp.p_one_sided < 0.05,
            )
        )
    return rows


def main(reps, jobs, methods):
    d = pd.read_csv(OUT / "c1_cm025_analysis_set.csv")[FEATURES]
    x = ((d - d.mean()) / d.std(ddof=0)).to_numpy()
    assert len(x) == 250 and np.isfinite(x).all()
    with parallel_config(backend="loky", inner_max_num_threads=1):
        batches = Parallel(n_jobs=jobs, verbose=5)(
            delayed(replicate)(x, s, r, methods) for r in range(reps) for s in SCENARIOS
        )
    res = pd.DataFrame([row for batch in batches for row in batch])
    assert len(res) == 4 * reps * len(methods) and np.isfinite(res.pehe).all()
    res.to_csv(OUT / "c0_semisynthetic_benchmark.csv", index=False)
    summ = res.groupby(["scenario", "learner"]).agg(
        n=("rep", "size"),
        pehe_mean=("pehe", "mean"),
        ate_bias=("ate_bias", "mean"),
        spearman_true=("spearman_true", "mean"),
        blp_slope=("blp_slope", "median"),
        blp_detect_rate=("blp_sig", "mean"),
    )
    summ.to_csv(OUT / "c0_semisynthetic_summary.csv")
    print(summ)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=3)
    args = ap.parse_args()
    main(args.reps, args.jobs, METHODS)
