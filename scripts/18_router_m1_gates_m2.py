"""Evaluate R1 under the locally frozen protocol, including nested stability selection."""
import argparse
import itertools
import warnings
from concurrent.futures import ProcessPoolExecutor
from importlib import import_module

import numpy as np
import pandas as pd
from scipy import stats

from immune_audit_common import POOL, ROOT, legacy
from router_stats import Fold, route

D1 = import_module("17_diag_d1_variance_decomposition")
OUT = ROOT / "results/tables/router"
TIERS = ("S", "C", "A1", "A2")
GLOB, ROUTER = "Global_Immune_Avg", "Router_conservative"
SEED = 20261201


def initialize(mat, arms, eligible, controls):
    global MATRIX, ARMS, ELIG, CONTROLS
    MATRIX, ARMS, ELIG, CONTROLS = mat, arms, eligible, controls
    warnings.filterwarnings("ignore", message="Mean of empty slice")


def top50(score, mask):
    indices = np.flatnonzero(mask & np.isfinite(score))
    return indices[np.argsort(score[indices], kind="stable")[:50]]


def ranking(score, y, pool):
    selected = top50(score, pool)
    held = y[selected]
    held = held[np.isfinite(held)]
    obs = pool & np.isfinite(y)
    hit, back = np.mean(held <= -2), np.mean(held >= 2)
    return dict(n_pool=pool.sum(), n_scored=obs.sum(), n_selected=len(selected),
                n_top_observed=len(held), top50_mean_z=held.mean(),
                top50_hit_rate=hit, top50_backfire_rate=back, u1=hit-back, u2=hit-2*back,
                auprc_z2=legacy.compute_auprc((y[obs] <= -2).astype(int), -score[obs]),
                fraction_abstained=np.isposinf(score[pool]).mean())


def fold_run(task):
    index, rec = task
    train = ARMS[ARMS.context.isin(POOL) & ARMS.study.ne(rec.study)]
    if rec.fold == "strict":
        train = train[train.model.ne(rec.model)]
        assert rec.model not in set(train.model)
    assert rec.study not in set(train.study)
    assert set(train.key) == set(rec.train_ids.split("|"))
    rng = np.random.default_rng(np.random.SeedSequence([SEED, index]))
    values = MATRIX.to_numpy().T
    ctx = Fold(train, values, ELIG, rec.context)
    tier, support, pred, eb, comparable = ctx.fit(ctx.full, score=True, resolve=True)
    pred["Standard_Kolde_RRA"] = legacy.kolde_rra_score(MATRIX[train.key]).to_numpy()[ELIG]
    pool = comparable & np.all(np.isfinite(list(pred.values())), axis=0)
    glob, target = pred[GLOB], pred["Context_Matched"]
    shuffled = tier.copy()
    shuffled[pool] = rng.permutation(tier[pool])
    pred["Router_placebo"] = route(shuffled, glob, eb, target)
    pred["Router_abstain"] = np.where(tier >= 2, np.inf, pred[ROUTER])
    pred["Router_flag_only"] = np.where(tier != 0, eb, glob)
    pred["Router_stable"], n_inner = ctx.stable(ctx.full, pred, eb, rng)
    top = top50(pred[ROUTER], pool)
    y = MATRIX[rec.arm].to_numpy()[ELIG]
    obs = pool & np.isfinite(y)
    meta = dict(fold=rec.fold, arm=rec.arm, context=rec.context, study=rec.study,
                model=rec.model)
    results = {k: [] for k in ("arms", "tiers", "alarm", "stability", "controls", "training")}
    for method, score in pred.items():
        for name, mask in (("train_selected", pool), ("observed_rerank", obs)):
            results["arms"].append(dict(**meta, method=method, evaluation=name,
                                        **ranking(score, y, mask)))
    for i, label in enumerate(TIERS):
        mask = obs & (tier == i)
        entry = dict(**meta, tier=label, n_train=int((pool & (tier == i)).sum()),
                     n_observed=int(mask.sum()), n_top50=int((tier[top] == i).sum()),
                     n_direct=int(((support == 2) & pool & (tier == i)).sum()),
                     n_indirect=int(((support == 1) & pool & (tier == i)).sum()))
        for name, s in (("router", pred[ROUTER]), ("global", glob)):
            valid = mask.sum() >= 10 and np.ptp(y[mask]) > 0 and np.ptp(s[mask]) > 0
            entry["rho_" + name] = stats.spearmanr(y[mask], s[mask]).statistic if valid else np.nan
        results["tiers"].append(entry)
    for name, group in (("alarm", tier >= 2), ("non_alarm", tier < 2)):
        mask = obs & (glob <= -2) & group
        n, events = int(mask.sum()), int((y[mask] >= 2).sum())
        results["alarm"].append(dict(**meta, group=name, n=n, events=events,
                                     rate=events/n if n else np.nan))
    for label, control in CONTROLS.items():
        for i, category in enumerate(TIERS):
            results["controls"].append(dict(**meta, axis=label, tier=category,
                                            n=int((pool & control & (tier == i)).sum())))
    lists = {m: [] for m in (GLOB, "Fixed_EB", ROUTER, "Router_stable")}
    inner_counts = []
    for _ in range(20):
        sample = ctx.sample(ctx.full, rng)
        if not sample & ctx.context_mask[rec.context]:
            continue
        _, _, sub, sub_eb, available = ctx.fit(sample, score=True)
        sub["Router_stable"], valid_inner = ctx.stable(sample, sub, sub_eb, rng)
        inner_counts.append(valid_inner)
        valid = pool & available & np.all(np.isfinite([sub[m] for m in lists]), axis=0)
        for name, tops in lists.items():
            tops.append(set(top50(sub[name], valid)))
    for name, tops in lists.items():
        pairs = [len(a & b) / len(a | b) for a, b in itertools.combinations(tops, 2) if a | b]
        results["stability"].append(dict(**meta, method=name, outer_valid=len(tops), n_pairs=len(pairs),
                                         jaccard=np.mean(pairs) if pairs else np.nan))
    results["training"].append(dict(**meta, n_train_arms=len(train), n_train_studies=train.study.nunique(),
                                    train_ids="|".join(train.key), n_inner=n_inner,
                                    inner_valid_by_outer="|".join(map(str, inner_counts))))
    ctx.clear()
    return results


def main(workers):
    mat, am, med = D1.build_arm_matrix()
    genes = med[med > -0.6].index.intersection(mat.index)
    eligible = mat.index.get_indexer(genes)
    controls = {"MHC_I_IFN": genes.isin(D1.MHC_IFN),
                "GPI": genes.isin(pd.read_csv(D1.GPI).gene)}
    records = pd.read_csv(ROOT / "results/tables/december_audit/m2_training.csv")
    # Namedtuples from itertuples cannot be pickled under Windows spawn.
    from types import SimpleNamespace
    tasks = list(enumerate(SimpleNamespace(**r) for r in records.to_dict("records")))
    results = {}
    with ProcessPoolExecutor(workers, initializer=initialize, initargs=(mat, am, eligible, controls)) as p:
        for i, batch in enumerate(p.map(fold_run, tasks), 1):
            for k, rows in batch.items():
                results.setdefault(k, []).extend(rows)
            if i % 5 == 0 or i == len(tasks):
                print(f"{i}/{len(tasks)} folds evaluated", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    for key, rows in results.items():
        pd.DataFrame(rows).to_csv(OUT / f"r1_{key}.csv", index=False, encoding="utf-8-sig")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", default=6, type=int)
    main(parser.parse_args().workers)
