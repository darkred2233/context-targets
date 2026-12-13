"""Design planning only. No external outcomes or source files needed."""

from importlib import import_module

import numpy as np
import pandas as pd
from scipy.stats import rankdata

p1 = import_module("25_r1_equal_budget")
OUT = p1.OUT
N_SIM = 5000
GRID = (3, 5, 6, 8, 10, 12, 15, 18, 24, 30)


def rejection(d):
    """Vectorized ranks, exact one-sided 5% Wilcoxon for each row."""
    d = np.round(d, 12)
    ranks = np.nan_to_num(
        rankdata(np.where(d == 0, np.nan, abs(d)), axis=1, nan_policy="omit") * 2
    ).astype(int)
    negative = (ranks * (d < 0)).sum(axis=1)
    out = []
    for row, limit in zip(ranks.tolist(), negative.tolist()):
        nz = [r for r in row if r]
        width = len(nz) + 1
        if width < 6 or limit * 2 >= sum(nz):
            out.append(False)
            continue
        poly = 1
        mask = (1 << (width * (limit + 1))) - 1
        for r in nz:
            poly = (poly + (poly << (r * width))) & mask
        out.append(20 * (poly % ((1 << width) - 1)) <= 2 ** len(nz))
    return np.array(out)


def simulate():
    rows = []
    # Independent studies, one comparison per study. Risk heterogeneity is a sensitivity scenario.
    for i, (k, m) in enumerate([(1, 30), (3, 150), (6, 298)]):
        for j, (scenario, a, b, conc) in enumerate(
            [
                ("null", 0.0431, 0.0431, None),
                ("attenuated", 0.111, 0.0431, None),
                ("history", 0.1788, 0.0431, None),
                ("heterogeneous", 0.1788, 0.0431, 9),
            ]
        ):
            rng = np.random.default_rng(np.random.SeedSequence([p1.SEED, i, j]))

            def rate(n, p):
                size = (N_SIM, max(GRID))
                prob = p if conc is None else rng.beta(conc * p, conc * (1 - p), size)
                return rng.binomial(n, prob, size) / n

            d = rate(k, a) - rate(m, b)
            for s in GRID:
                reject = rejection(d[:, :s]).mean()
                rows.append(
                    dict(
                        scenario=scenario,
                        n_alarm=k,
                        n_other=m,
                        p_alarm=a,
                        p_other=b,
                        studies=s,
                        min_p=2.0**-s,
                        replicates=N_SIM,
                        rejection=reject,
                        mcse=np.sqrt(reject * (1 - reject) / N_SIM),
                        mean_nonzero=np.count_nonzero(d[:, :s], axis=1).mean(),
                    )
                )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    power = simulate()
    power.to_csv(OUT / "p0_power.csv", index=False)
    print(
        power.pivot(
            index=["scenario", "n_alarm"], columns="studies", values="rejection"
        )
        .round(3)
        .to_string()
    )
