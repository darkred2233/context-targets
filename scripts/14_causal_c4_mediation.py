"""Arm-specific descriptive mediation of archival 9p21.3 status with bootstrap and sensitivity."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.special import expit

from causal_utils import SEED, rmst_pseudo

OUT = Path(__file__).resolve().parents[1] / "results/tables/causal"
COV = ["age_z", "male", "mskcc_int", "prior_tx", "sample_met"]
H = 24.0


def matrices(a, m, c):
    return np.column_stack([np.ones(len(a)), a, c]), np.column_stack(
        [np.ones(len(a)), a, m, a * m, c]
    )


def effects(a, m, c, t, e, sensitivity=False):
    y = rmst_pseudo(t, e, H)
    xm, xy = matrices(a, m, c)
    bm = np.linalg.lstsq(xm, m, rcond=None)[0]
    by = np.linalg.lstsq(xy, y, rcond=None)[0]
    m0 = (xm @ bm - bm[1] * a).mean()
    direct = by[1] + by[3] * m0
    slope = by[2] + by[3]
    indirect = bm[1] * slope
    if not sensitivity:
        return np.array([direct, indirect, direct + indirect])
    ratio = np.std(y - xy @ by) / np.std(m - xm @ bm)
    rho_zero = slope / np.hypot(slope, ratio)
    return [
        dict(
            residual_rho=r,
            indirect_months=bm[1] * (slope - ratio * r / np.sqrt(1 - r * r)),
            rho_to_zero=rho_zero,
            exposure_to_mediator=bm[1],
        )
        for r in [-0.5, -0.3, -0.1, 0, 0.1, 0.3, 0.5]
    ]


def risk_evalues(a, m, c, t, e):
    # Separate estimand for E-values: risk of death by 24m; arm-level censoring KM.
    ts = np.unique(t[(e == 0) & (t <= H)])
    risk = np.array([(t >= v).sum() for v in ts])
    cens = np.array([((t == v) & (e == 0)).sum() for v in ts])
    surv = np.r_[1.0, np.cumprod(1.0 - cens / risk)]
    g = surv[np.searchsorted(ts, np.minimum(t, H), side="left")]
    obs = (t >= H) | (e == 1)
    y = ((t <= H) & (e == 1)).astype(int)
    xm, xy = matrices(a, m, c)
    bm = np.linalg.lstsq(xm, m, rcond=None)[0]
    b = (
        sm.GLM(y[obs], xy[obs], family=sm.families.Binomial(), freq_weights=1 / g[obs])
        .fit()
        .params
    )
    residual = m - xm @ bm

    def risk_am(av, mv):
        # Standardize over empirical covariates and the empirical mediator residual distribution.
        med = (bm[0] + bm[1] * mv + c @ bm[2:])[:, None] + residual
        return expit(
            (b[0] + b[1] * av + c @ b[4:])[:, None] + (b[2] + b[3] * av) * med
        ).mean()

    r00, r10, r11 = risk_am(0, 0), risk_am(1, 0), risk_am(1, 1)
    out = []
    for name, rr in [("NDE", r10 / r00), ("NIE", r11 / r10)]:
        oriented = max(rr, 1 / rr)
        out.append(
            dict(
                effect=name,
                death_risk_ratio=rr,
                approx_mediational_E_value=oriented
                + np.sqrt(oriented * (oriented - 1)),
            )
        )
    return out


def main(mediator, boots):
    d = pd.read_csv(OUT / "c1_cm025_analysis_set.csv").merge(
        pd.read_csv(OUT / "c1_cm025_outcomes_LOCKED.csv"),
        on="patient_id",
        validate="one_to_one",
    )
    d = d.dropna(subset=["del9p21", mediator, "os_m", "os_event", *COV])
    rng = np.random.default_rng(SEED)
    results = []
    sens = []
    evalues = []
    all_boot = []
    points = []
    for arm, g in d.groupby("nivo"):
        name = ["everolimus", "nivolumab"][arm]
        vals = [
            g.del9p21.to_numpy(),
            g[mediator].to_numpy(),
            g[COV].to_numpy(),
            g.os_m.to_numpy(),
            g.os_event.to_numpy(),
        ]
        point = effects(*vals)
        points.append(point)
        bucket = []
        for _ in range(boots):
            ix = rng.integers(0, len(g), len(g))
            bucket.append(effects(*(v[ix] for v in vals)))
        bucket = np.array(bucket)
        all_boot.append(bucket)
        for j, effect in enumerate(["NDE", "NIE", "TE"]):
            lo, hi = np.quantile(bucket[:, j], [0.025, 0.975])
            results.append(
                dict(
                    arm=name,
                    n=len(g),
                    deletions=int(g.del9p21.sum()),
                    effect=effect,
                    estimate=point[j],
                    ci_low=lo,
                    ci_high=hi,
                    prop_mediated=point[1] / point[2]
                    if j == 1 and point[1] * point[0] > 0 and point[2] != 0
                    else np.nan,
                )
            )
        sens.extend(dict(arm=name, **row) for row in effects(*vals, sensitivity=True))
        evalues.extend(dict(arm=name, **row) for row in risk_evalues(*vals))
    lo, hi = np.quantile(all_boot[1][:, 1] - all_boot[0][:, 1], [0.025, 0.975])
    results.append(
        dict(
            arm="nivo_minus_evero",
            effect="NIE_difference",
            estimate=points[1][1] - points[0][1],
            ci_low=lo,
            ci_high=hi,
        )
    )
    pd.DataFrame(results).to_csv(OUT / f"c4_mediation_{mediator}.csv", index=False)
    pd.DataFrame(sens).to_csv(OUT / f"c4_rho_{mediator}.csv", index=False)
    pd.DataFrame(evalues).to_csv(OUT / f"c4_evalues_{mediator}.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mediator", choices=["cd8", "ctl_ifn"], default="ctl_ifn")
    ap.add_argument("--n-boot", type=int, default=2000)
    args = ap.parse_args()
    main(args.mediator, args.n_boot)
