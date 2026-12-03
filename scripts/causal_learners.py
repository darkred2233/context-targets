"""Common out-of-sample estimators for C0 and C1. All inputs are patient-level."""

import os
import hashlib
from pathlib import Path
from functools import lru_cache

import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import StratifiedKFold

from causal_utils import SEED, linear_interaction, rmst_pseudo

FEATURES = [
    "cd8",
    "nk",
    "mhc_resid",
    "ctl_ifn",
    "emt",
    "age_z",
    "mskcc_int",
    "prior_tx",
]
METHODS = [
    "cd8_interaction",
    "linear_interaction",
    "t_learner_gbm",
    "dr_learner_gbm",
    "causal_forest_dml",
    "causalpfn",
]


def booster():
    return HistGradientBoostingRegressor(
        max_iter=60, max_leaf_nodes=7, min_samples_leaf=8, random_state=SEED
    )


def score_from_train(x, w, y, xv, wv, yv):
    mu0, mu1 = [
        Ridge(alpha=1).fit(x[w == arm], y[w == arm]).predict(xv) for arm in (0, 1)
    ]
    return mu1 - mu0 + 2 * wv * (yv - mu1) - 2 * (1 - wv) * (yv - mu0)


@lru_cache(maxsize=1)
def checkpoint():
    import torch
    from causalpfn import CATEEstimator

    torch.set_num_threads(1)

    class CachedPFN(CATEEstimator):
        def load_model(self):
            # Reuse fixed pretrained weights. fit() resets all training data and scaling.
            if self.icl_model is None:
                super().load_model()

    path = Path(
        os.getenv(
            "CAUSALPFN_CHECKPOINT",
            Path(__file__).resolve().parents[1]
            / "data_raw/causal_models/causalpfn_v0.pt",
        )
    )
    with path.open("rb") as h:
        if (
            hashlib.file_digest(h, "sha256").hexdigest()
            != "4f0f53717f1c62426fe98faa0459d33bc8f9862a87e8484ca3869ca899e7841d"
        ):
            raise ValueError("Unrecognized CausalPFN checkpoint")
    return CachedPFN(device=torch.device("cpu"), model_path=str(path), verbose=False)


def predict_method(name, x, w, y, xv, seed):
    if name == "cd8_interaction":
        design = np.column_stack([np.ones(len(w)), x, w, w * x[:, 0]])
        b = np.linalg.lstsq(design, y, rcond=None)[0]
        return b[-2] + b[-1] * xv[:, 0]
    if name == "linear_interaction":
        return linear_interaction(x, w, y, xv)
    if name == "t_learner_gbm":
        preds = [booster().fit(x[w == a], y[w == a]).predict(xv) for a in (0, 1)]
        return preds[1] - preds[0]
    if name == "dr_learner_gbm":
        gamma = np.empty(len(y))
        for tr, ev in StratifiedKFold(5, shuffle=True, random_state=seed).split(x, w):
            gamma[ev] = score_from_train(x[tr], w[tr], y[tr], x[ev], w[ev], y[ev])
        return booster().fit(x, gamma).predict(xv)
    if name == "causal_forest_dml":
        from econml.dml import CausalForestDML
        from sklearn.dummy import DummyClassifier

        m = CausalForestDML(
            model_y=Ridge(),
            model_t=DummyClassifier(strategy="prior"),
            discrete_treatment=True,
            n_estimators=200,
            min_samples_leaf=5,
            random_state=seed,
            n_jobs=1,
            inference=False,
        )
        return m.fit(y, w, X=x).effect(xv)
    if name == "causalpfn":
        import torch

        torch.manual_seed(seed)
        est = checkpoint()
        est.fit(x.astype("float32"), w.astype("float32"), y.astype("float32"))
        return est.estimate_cate(xv.astype("float32")).ravel()
    raise ValueError(name)


def crossfit(x, w, time, event, horizon, seed, methods):
    gamma = np.empty(len(w))
    predictions = {m: np.empty(len(w)) for m in methods}
    test_halves = []
    for tr, ev in StratifiedKFold(2, shuffle=True, random_state=seed).split(x, w):
        y = rmst_pseudo(time[tr], event[tr], horizon, group=w[tr])
        yv = rmst_pseudo(time[ev], event[ev], horizon, group=w[ev])
        gamma[ev] = score_from_train(x[tr], w[tr], y, x[ev], w[ev], yv)
        for m in methods:
            predictions[m][ev] = predict_method(m, x[tr], w[tr], y, x[ev], seed)
        test_halves.append(ev)
    return predictions, gamma, test_halves
