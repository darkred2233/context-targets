"""Reproducible post-hoc checks for the 37-arm benchmark. No sealed output is replaced."""

from __future__ import annotations
from importlib import import_module
from pathlib import Path
import argparse
import hashlib
import itertools
import sys
import zipfile
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr, binomtest
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
c = import_module("48_cheruiyot_cytokine_sensitivity")
v, B = c.v, c.bench
BASE = v.OUT
SEED = 20261219
METHODS = ["Core", "Global", "Tail", "RRA", "R4_Core", "R4"]
MODELS = c.MODELS
GMT_HASH = "417d34232f689fbfcd9c6f292eaf4acc6d4b3c94da1151652fbb33a4024f4c36"


def save(x, name):
    pd.DataFrame(x).to_csv(
        OUT / (name + ".csv"), index=False, float_format="%.10g", encoding="utf-8-sig"
    )


def bh(p):
    p = np.asarray(p)
    order = p.argsort()
    q = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[
        ::-1
    ]
    return np.minimum(1, q[order.argsort()])


def flip(matrix):
    # Rows are endpoints. One shared sign per independent unit.
    n = matrix.shape[1]
    s = np.array(list(itertools.product([-1, 1], repeat=n)), float)
    obs = np.abs(matrix.sum(axis=1))
    return (np.abs(matrix @ s.T) >= obs[:, None] - 1e-10).mean(axis=1)


def external():
    books = {}
    orth = B.p27.orthology()
    try:
        return {
            r.arm: (str(r.pmid), B.p28.normalize(B.p28.read_effect(r, books, orth)))
            for r in B.p27.table().itertuples()
            if r.status == "primary"
        }
    finally:
        for book in books.values():
            book.close()


def primary(data):
    w, meta, med, dm = data
    core = meta[
        meta.qc_tier.eq("CORE_GENOMEWIDE")
        & ~meta.control_arm.str.contains("Mutation:", na=False, regex=False)
        & ~meta.screen_id.isin(v.NON_PARENTAL_OR_NON_KO)
    ]
    mat, arms = v.build_arm_matrix(
        v.align_orthology_and_hgnc(w, core, med.index), core, dm
    )
    pd.testing.assert_frame_equal(arms, pd.read_csv(BASE / "parental_arms.csv"))
    arms = arms[arms.context.isin(v.POOL)].reset_index(drop=True)
    mat = mat[arms.key]
    genes = c.active_genes(mat, med)
    assert len(genes) == 2737
    mouse = arms[arms.species.eq("Mus_musculus")]
    rows = []
    for design, a, g in [
        ("all", arms, genes),
        ("mouse_fixed", mouse, genes),
        ("mouse_reselected", mouse, c.active_genes(mat[mouse.key], med)),
    ]:
        rows.append(
            dict(
                design=design,
                n_genes=len(g),
                n_arms=len(a),
                studies=a.study.nunique(),
                contexts=a.context.nunique(),
                **c.variance(mat, a, g).to_dict(),
            )
        )
    save(rows, "variance")
    return mat, arms, genes, med, dm


def train_score(mat, train, index, disc):
    # If an entire context is absent, give it zero weight. Script 44 otherwise unchanged.
    contexts = [ctx for ctx in v.POOL if ctx in set(train.context)]
    with patch.object(v, "POOL", contexts):
        env, tumor, glob, w = v.compute_shrunk_scores(mat[train.key], train, index)
    eligible = (
        env.count(axis=1).gt(0)
        & disc.expressed
        & disc.t_observed
        & ~disc.t_harm
        & env.max(axis=1).lt(2.5)
        & disc.pass_3d
        & ~disc.TSG
    )
    offset = eligible.astype(float) * (1 + tumor.max() - tumor.min())
    score = pd.DataFrame(
        dict(
            Core=-tumor,
            Global=-glob,
            Tail=-tumor + disc.bonus,
            RRA=-v.legacy.kolde_rra_score(mat[train.key]).reindex(index),
            R4_Core=-tumor + offset,
            R4=-tumor + disc.bonus + offset,
        )
    )
    rank = score.rank(method="first", ascending=False, na_option="bottom").astype(int)
    return rank, glob, env.max(axis=1).ge(2.5) & env.min(axis=1).le(-2.5)


def evaluate(rank, y, study, arm, glob, alarm, ks, hist, alarms, trends):
    bg = (y.le(-2).sum() - y.ge(2).sum()) / len(y)
    yy = y.reindex(rank.index)
    for flag in [True, False]:
        sub = yy[(glob <= -2) & (alarm == flag)].dropna()
        alarms.append(
            dict(
                study=study,
                arm=arm,
                alarm=flag,
                n=len(sub),
                events=sub.ge(2).sum(),
                rate=sub.ge(2).mean(),
            )
        )
    for m in METHODS:
        z = yy.loc[rank[m].sort_values().index]
        hits = z.le(-2).cumsum().to_numpy()
        harm = z.ge(2).cumsum().to_numpy()
        n = z.notna().cumsum().to_numpy()
        rows = []
        for k in ks:
            obs = n[k - 1]
            net = hits[k - 1] - harm[k - 1]
            rate = net / obs if obs else np.nan
            rows.append(
                (
                    study,
                    arm,
                    m,
                    k,
                    len(y),
                    bg,
                    obs,
                    hits[k - 1],
                    harm[k - 1],
                    net / k,
                    rate,
                    rate - bg,
                )
            )
        hist.extend(rows)
        if trends is not None:
            ids = np.flatnonzero(z.notna())
            # Positive rho means stronger sensitization toward the top.
            trends.append(
                dict(
                    study=study,
                    arm=arm,
                    method=m,
                    n=len(ids),
                    rho_rank_z=spearmanr(ids, z.iloc[ids]).statistic,
                )
            )


def summarize(hist, alarms, prefix):
    labels = [
        "study",
        "arm",
        "method",
        "k",
        "library_n",
        "library_net",
        "observed",
        "hits",
        "reverse",
        "planned",
        "measured",
        "excess",
    ]
    h = pd.DataFrame(hist, columns=labels)
    s = h.groupby(["study", "method", "k"], as_index=False)[labels[4:]].mean()
    mean = s.groupby(["method", "k"])[labels[4:]].mean().reset_index()
    mean["n_studies_measured"] = s.groupby(["method", "k"]).measured.count().to_numpy()
    save(h, prefix + "_arms")
    save(s, prefix + "_studies")
    save(mean, prefix + "_mean")
    a = pd.DataFrame(alarms)
    save(a, prefix + "_alarms")
    pairs = a.pivot(index=["study", "arm"], columns="alarm", values="rate").dropna()
    rates = (
        pairs.groupby(level=0)
        .mean()
        .rename(columns={True: "alarm", False: "non_alarm"})
    )
    save(rates.reset_index(), prefix + "_alarm_studies")
    return s


def ranking(mat, arms, disc, p0):
    ix = disc.index
    rank, glob, alarm = train_score(mat, arms, ix, disc)
    assert np.array_equal(rank.values, disc[METHODS].values)
    assert np.allclose(glob, disc.Global_Immune_Avg)
    assert alarm.equals(disc.r1_tier_clean.isin(["A1", "A2"]))
    rows, al, tr = [], [], []
    for arm, (study, y) in p0.items():
        evaluate(rank, y, study, arm, glob, alarm, range(10, 501), rows, al, tr)
    assert len(p0) == 10
    s = summarize(rows, al, "p0")
    ref = pd.read_csv(BASE / "p0_clean_parental_studies.csv", dtype={"pmid": str})
    check = ref.merge(
        s,
        left_on=["pmid", "method", "k"],
        right_on=["study", "method", "k"],
        validate="1:1",
    )
    assert (
        len(check) == 60
        and np.allclose(check.planned, check.net_planned)
        and np.allclose(check.measured, check.net)
    )
    save(tr, "p0_full_rank")
    save(
        pd.DataFrame(tr).groupby(["method", "study"], as_index=False).rho_rank_z.mean(),
        "p0_full_rank_study",
    )
    old = pd.read_csv(v.ROOT / "results/tables/december_audit/m2_training.csv")
    folds = old[old.fold.eq("strict") & old.arm.isin(arms.key)]
    assert folds.arm.nunique() == len(folds) == 36 and folds.study.nunique() == 16
    h, al, audit = [], [], []
    for rec in folds.itertuples():
        test = arms[arms.key.eq(rec.arm)].iloc[0]
        train = arms[arms.study.ne(test.study) & arms.model.ne(test.model)]
        assert set(train.key) == (set(rec.train_ids.split("|")) & set(arms.key))
        assert test.study == rec.study and test.model == rec.model
        r, g, f = train_score(mat, train, ix, disc)
        audit.append(
            dict(
                test=rec.arm,
                study=rec.study,
                model=rec.model,
                n_train=len(train),
                missing="|".join(sorted(set(v.POOL) - set(train.context))),
                training="|".join(train.key),
            )
        )
        evaluate(
            r,
            mat[rec.arm].dropna(),
            rec.study,
            rec.arm,
            g,
            f,
            [10, 25, 50, 100, 200, 500],
            h,
            al,
            None,
        )
    save(audit, "loso_folds")
    si = summarize(h, al, "loso")
    rows = []
    for label, frame in [("P0", s), ("LOSO", si)]:
        x = frame.pivot(index="study", columns=["method", "k"], values="planned")
        diff = {f"Core_minus_{m}_100": x["Core", 100] - x[m, 100] for m in METHODS[1:]}
        diff["Core_1_25_minus_26_100"] = (x["Core", 25] - x["Core", 100]) * 4 / 3
        d = pd.DataFrame(diff)
        save(d.reset_index(), label.lower() + "_paired")
        rng = np.random.default_rng(SEED)
        draws = rng.integers(len(d), size=(10000, len(d)))
        lo, hi = np.quantile(d.values[draws].mean(axis=1), [0.025, 0.975], axis=0)
        p = flip(d.values.T)
        for name, lower, upper, prob, q in zip(d, lo, hi, p, bh(p)):
            z = d[name]
            rows.append(
                dict(
                    source=label,
                    comparison=name,
                    n=len(z),
                    delta=z.mean(),
                    median=z.median(),
                    positive=(z > 1e-12).sum(),
                    resample_low=lower,
                    resample_high=upper,
                    flip_ref=prob,
                    bh_ref=q,
                )
            )
    save(rows, "paired_sensitivity")
    t = pd.read_csv(BASE / "risk_recall_by_pathway_cluster.csv")
    rr = [set(i.split("|")) for i in t.genes]
    risk = set.union(*rr)
    maxz = set(disc[disc.alert].index) & risk
    glob = set(disc.nlargest(int(disc.alert.sum()), "Global_Immune_Avg").index) & risk
    rows = []
    for unit, a, b, n in [
        ("gene", maxz, glob, len(risk)),
        (
            "pathway",
            {i for i, r in enumerate(rr) if r & maxz},
            {i for i, r in enumerate(rr) if r & glob},
            len(rr),
        ),
    ]:
        rows.append(
            dict(
                unit=unit,
                n=n,
                both=len(a & b),
                max_only=len(a - b),
                global_only=len(b - a),
                neither=n - len(a | b),
                p_exact=binomtest(len(a - b), len(a ^ b)).pvalue,
            )
        )
    save(rows, "risk_paired")


def cytokines(sheets, med, dm, disc, active):
    counts, lfc = sheets
    raw, meta, qc = c.prepare(counts, lfc)
    aligned = v.align_orthology_and_hgnc(raw, meta, med.index)
    add, extra = v.build_arm_matrix(aligned, meta, dm)
    symbols = counts.Gene.map(lambda g: g.strip() if isinstance(g, str) else "")
    symbols = symbols[symbols.ne("") & ~symbols.str.startswith("NO_SITE")]

    # Identify unique mappings by passing auxiliary ids through the same resolver.
    # Exclude collisions from guide-level analysis; preserve 48's medians for Z.
    def resolve(series):
        df = pd.DataFrame({meta.screen_id.iloc[0]: series})
        return (
            v.align_orthology_and_hgnc(df, meta.iloc[:1], med.index).iloc[:, 0].dropna()
        )

    ids = pd.Series(np.arange(1, len(raw) + 1, dtype=float), index=raw.index)
    mapped = resolve(ids)
    # A median can hide odd collisions. Also resolve a deterministic shuffled ID.
    shuffled = ids.sample(frac=1, random_state=SEED)
    shuffled.index = ids.index
    test = resolve(shuffled)
    # v44 first groups identical uppercase symbols. Use the exact symbol map below.
    valid = mapped[mapped.mod(1).eq(0)]
    src = pd.Series(raw.index[valid.astype(int) - 1], index=valid.index)
    ok = test.reindex(src.index).to_numpy() == shuffled.reindex(src).to_numpy()
    src = src[ok]
    src = src[
        np.isclose(
            aligned.loc[src.index].values,
            raw.loc[src.values].values,
            rtol=0,
            atol=1e-12,
        ).all(axis=1)
    ]
    groups = symbols.groupby(symbols).indices
    src = src[src.map(lambda g: len(groups[g]) == 4)]

    def counts_log(cond):
        z = counts.loc[symbols.index, [m + "_" + cond for m in MODELS]].to_numpy(float)
        return np.log2(z / z.sum(axis=0) * 1e6 + 0.5)

    i, t, o, inp = map(counts_log, ["IFNg", "TNFa", "Output", "Input"])

    def scores(ct):
        return add[
            [
                extra.loc[
                    extra.model.eq(m.lower()) & extra.context.eq("Cytokine_" + ct),
                    "key",
                ].item()
                for m in MODELS
            ]
        ].set_axis(MODELS, axis=1)

    x, y = scores("IFNg"), scores("TNFa")
    universe = disc.index.intersection(x.dropna().index).intersection(y.dropna().index)
    assert len(universe) == 13976
    tops = disc.nsmallest(25, "Core").index
    old = pd.read_csv(c.OUT / "cheruiyot_top25_replication.csv").query('method=="Core"')
    for ct, frame in [("IFNg", x), ("TNFa", y)]:
        ref = old[old.context.eq("Cytokine_" + ct)].set_index("gene")
        assert np.allclose(ref.loc[tops, [m.lower() for m in MODELS]], frame.loc[tops])

    def input_baseline(data):
        # Refit the slope against the same DepMap intrinsic growth covariate.
        df = (
            pd.DataFrame(data, index=symbols, columns=meta.screen_id[:8])
            .groupby(level=0)
            .median()
        )
        h = v.align_orthology_and_hgnc(df, meta.iloc[:8], med.index)
        return pd.DataFrame(
            {m: v.legacy.resid_intrinsic(v.z(h[k]), dm)[0] for m, k in zip(MODELS, h)}
        )

    xi, yi = input_baseline(i - inp), input_baseline(t - inp)
    old["cluster"] = old.cluster.fillna("unassigned")
    auto = old[old.cluster.str.contains("Autophagy")].gene.unique()
    pools = {
        "Top25": tops,
        "Top100": disc.nsmallest(100, "Core").index,
        "Active": active,
        "Autophagy25": pd.Index(auto),
    }
    assert len(auto) == 10
    cov = []
    base = []
    refrows = []
    mixed = []
    rel = []
    clusters = old.drop_duplicates("gene").set_index("gene").cluster
    idx = np.array([groups[g] for g in src])
    direct = (i - t)[idx]
    offset = (
        pd.DataFrame(i - t, index=symbols).groupby(level=0).median().median().to_numpy()
    )
    direct = direct - offset
    assert np.allclose((i - o) - (t - o), i - t)
    for name, genes in pools.items():
        obs = genes.intersection(x.dropna().index).intersection(y.dropna().index)
        subset = obs.intersection(src.index)
        cov.append(
            dict(
                pool=name,
                requested=len(genes),
                measured=len(obs),
                in_frozen_universe=len(obs.intersection(universe)),
                four_guides=len(subset),
            )
        )
        a = x.loc[obs].values
        b = y.loc[obs].values
        for label, u, z in [
            ("both_Output", a, b),
            ("IFNg_Output_TNF_Input", a, yi.reindex(obs).values),
            ("IFNg_Input_TNF_Output", xi.reindex(obs).values, b),
        ]:
            finite = np.isfinite(u) & np.isfinite(z)
            refrows.append(
                dict(
                    pool=name,
                    comparison=label,
                    n=finite.sum(),
                    pooled_rho=spearmanr(u[finite], z[finite]).statistic,
                )
            )
        if name in ["Top25", "Top100"]:
            enrichment(name, obs, universe, x, y, base)
        if name == "Top25":
            assert len(subset) == 25
            overlap(a, b, clusters.reindex(obs).to_numpy())
        m = src.index.get_indexer(subset)
        mixed.extend(fit_components(name, direct[m]))
        rel.extend(split(name, (i - o)[idx[m]], (t - o)[idx[m]], direct[m]))
    save(cov, "coverage")
    save(refrows, "baselines")
    save(base, "enrichment")
    mixed = pd.DataFrame(mixed)
    ok = mixed.p_boundary_approx.notna()
    mixed.loc[ok, "q_boundary_approx"] = bh(mixed.loc[ok, "p_boundary_approx"])
    save(mixed, "delta_reml")
    save(rel, "reliability")
    # Include genes without exactly four guides in the full continuous test family.
    full = (
        pd.DataFrame(i - t, index=symbols, columns=meta.screen_id[:8])
        .groupby(level=0)
        .median()
    )
    full = v.align_orthology_and_hgnc(full, meta.iloc[:8], med.index).dropna() - offset
    full = full.loc[full.index.intersection(med.index)]
    assert len(active.intersection(full.index)) == 2737
    common = src.index[src.index.isin(full.index)]
    assert np.allclose(
        full.loc[common].values,
        np.median(direct[src.index.get_indexer(common)], axis=1),
    )
    tests(
        full.index,
        full.values,
        pools,
        clusters,
        src.index,
        (i - o)[idx],
        (t - o)[idx],
        direct,
    )
    return src.index


def enrichment(name, obs, universe, x, y, rows):
    from scipy.stats import hypergeom

    assert set(obs) <= set(universe)
    rng = np.random.default_rng(SEED)
    # Resample whole genes, preserving each eight-model profile and both conditions.
    draws = np.stack(
        [rng.choice(len(universe), len(obs), replace=False) for _ in range(10000)]
    )
    for label, mat in [("IFNg", x), ("TNFa", y), ("joint", None)]:
        resp = (
            (mat.loc[universe] <= -2)
            if mat is not None
            else (x.loc[universe] <= -2) & (y.loc[universe] <= -2)
        )
        h = resp.loc[obs]
        for m in MODELS:
            rows.append(
                dict(
                    pool=name,
                    condition=label,
                    model=m,
                    n=len(obs),
                    hits=h[m].sum(),
                    baseline_n=len(universe),
                    baseline_hits=resp[m].sum(),
                    rate=h[m].mean(),
                    background=resp[m].mean(),
                    p_reference=hypergeom.sf(
                        h[m].sum() - 1, len(universe), resp[m].sum(), len(obs)
                    ),
                )
            )
        null = resp.values.sum(1)[draws].sum(1)
        rows.append(
            dict(
                pool=name,
                condition=label,
                model="pooled",
                n=h.size,
                hits=h.values.sum(),
                baseline_n=resp.size,
                baseline_hits=resp.values.sum(),
                rate=h.values.mean(),
                background=resp.values.mean(),
                p_reference=(1 + (null >= h.values.sum()).sum()) / (1 + len(null)),
            )
        )


def overlap(x, y, cluster):
    rng = np.random.default_rng(SEED)
    cluster = np.array(
        [k if k != "unassigned" else f"unknown_{j}" for j, k in enumerate(cluster)]
    )
    ids = np.unique(cluster)
    modules = [np.flatnonzero(cluster == i) for i in ids]
    perms = np.array(list(itertools.permutations(range(8))))
    rows = []
    for threshold in [1.5, 2.0, 2.5]:
        a, b = x <= -threshold, y <= -threshold
        joint, either = a & b, a | b
        est = []
        for _ in range(5000):
            g = np.concatenate(
                [modules[j] for j in rng.integers(len(ids), size=len(ids))]
            )
            m = rng.integers(8, size=8)
            sel = np.ix_(g, m)
            if either[sel].any():
                est.append(joint[sel].sum() / either[sel].sum())
        # One reordering for all genes preserves gene marginals and model profiles.
        cross = a.astype(int).T @ b.astype(int)
        ref = cross[np.arange(8), perms].sum(1)
        loo = (joint.sum() - joint.sum(0)) / (either.sum() - either.sum(0))
        rows.append(
            dict(
                threshold=threshold,
                n_modules=len(ids),
                n_valid=len(est),
                ifng=a.sum(),
                tnfa=b.sum(),
                n_shared_genes=joint.any(1).sum(),
                joint=joint.sum(),
                union=either.sum(),
                opposite=((a & (y >= threshold)) | (b & (x >= threshold))).sum(),
                jaccard=joint.sum() / either.sum(),
                two_way_low=np.quantile(est, 0.025),
                two_way_high=np.quantile(est, 0.975),
                loo_min=loo.min(),
                loo_max=loo.max(),
                permutation_mean=ref.mean(),
                permutation_tail=(ref >= joint.sum()).mean(),
            )
        )
    save(rows, "paired_overlap")


def split(name, x, y, d):
    # Equal precision comparison: choose two of four guides per gene, reverse both halves.
    rng = np.random.default_rng(SEED)
    items = []
    pairs = np.array(list(itertools.combinations(range(4), 2)))
    assert all(not set(i) & set(j) for i, j in zip(pairs, pairs[::-1]))
    n = 300 if len(x) > 200 else 1000

    def corr(a, b):
        def cr(u):
            r = rankdata(u.reshape(len(u), -1), axis=1)
            r -= r.mean(axis=1, keepdims=True)
            return r / np.linalg.norm(r, axis=1, keepdims=True)

        return (cr(a) * cr(b)).sum(1)

    blocks = [z[:, pairs, :].mean(axis=2) for z in [x, y, d]]
    genes = np.arange(len(x))
    for _ in range(n // 20):
        pick = rng.integers(6, size=(20, len(x)))
        a, b, e, f, g, h = [z[genes, k] for z in blocks for k in (pick, 5 - pick)]
        rx, ry = corr(a, b), corr(e, f)
        cross = (corr(a, f) + corr(b, e)) / 2
        ceiling = np.sqrt(np.where((rx > 0) & (ry > 0), rx * ry, np.nan))

        def center(z):
            return (
                z
                - z.mean(1, keepdims=True)
                - z.mean(2, keepdims=True)
                + z.mean((1, 2), keepdims=True)
            )

        items.append(
            pd.DataFrame(
                dict(
                    same=(corr(a, e) + corr(b, f)) / 2,
                    cross=cross,
                    ifng_self=rx,
                    tnfa_self=ry,
                    classical_reference=ceiling,
                    cross_over_reference=cross / ceiling,
                    gap=ceiling - cross,
                    delta=corr(g, h),
                    delta_double_centered=corr(center(g), center(h)),
                )
            )
        )
    res = pd.concat(items, ignore_index=True)
    return [
        dict(
            pool=name,
            metric=key,
            splits=n,
            valid=len(w.dropna()),
            median=w.median(),
            split_low=w.quantile(0.025),
            split_high=w.quantile(0.975),
        )
        for key, w in res.items()
    ]


def fit_components(name, d):
    # Balanced crossed random intercepts for paired treatment contrasts.
    # Components: gene, model, guide within gene, gene x model, residual.
    # Restricted likelihood in five orthogonal ANOVA strata, intercept removed.
    from scipy.stats import chi2

    g, r, m = d.shape
    u = d - d.mean()
    gene = u.mean((1, 2), keepdims=True)
    model = u.mean((0, 1), keepdims=True)
    guide = u.mean(2, keepdims=True) - gene
    interaction = u.mean(1, keepdims=True) - gene - model
    eps = u - gene - model - guide - interaction
    ss = np.array(
        [
            (np.broadcast_to(z, d.shape) ** 2).sum()
            for z in (gene, model, guide, interaction, eps)
        ]
    )
    df = np.array([g - 1, m - 1, g * (r - 1), (g - 1) * (m - 1), g * (r - 1) * (m - 1)])
    assert df.sum() == d.size - 1 and np.isclose(ss.sum(), (u * u).sum())
    load = np.array(
        [
            [r * m, 0, m, r, 1],
            [0, g * r, 0, r, 1],
            [0, 0, m, 0, 1],
            [0, 0, 0, r, 1],
            [0, 0, 0, 0, 1],
        ],
        float,
    )

    def fit(fixed):
        def obj(theta):
            lam = load @ theta
            return (df @ np.log(lam) + (ss / lam).sum()) / 2, load.T @ (
                (df - ss / lam) / lam
            ) / 2

        bounds = [(0, 0) if i == fixed else (0, None) for i in range(4)] + [
            (1e-9, None)
        ]
        start = np.maximum(1e-5, np.linalg.solve(load, ss / df))
        result = minimize(
            obj,
            start,
            bounds=bounds,
            jac=True,
            method="L-BFGS-B",
            options={"ftol": 1e-13, "maxiter": 1000, "maxls": 60},
        )
        if not result.success:
            raise RuntimeError(result.message)
        return result

    full = fit(None)
    rows = []
    for j, key in enumerate(
        ["gene", "model", "guide_in_gene", "gene_model", "residual"]
    ):
        lr = max(0, 2 * (fit(j).fun - full.fun)) if j in (0, 3) else np.nan
        rows.append(
            dict(
                pool=name,
                genes=g,
                component=key,
                variance=full.x[j],
                share=full.x[j] / full.x.sum(),
                ratio_residual=full.x[j] / full.x[-1],
                LR=lr,
                p_boundary_approx=1 if lr == 0 else 0.5 * chi2.sf(lr, 1),
            )
        )
    return rows


def tests(index, delta, pools, cluster, split_idx, xi, yt, direct):
    # Test the union of all genes/panels, not only selected hits. Sign flips act
    # on model columns. Separate annotations do not constitute replication.
    df = pd.DataFrame(delta, index=index, columns=MODELS)
    out = []
    values = []

    def group(kind, key, title, names):
        sub = df.index.intersection(names)
        if len(sub) < 2:
            return
        values.append(df.loc[sub].median(axis=0).values)
        out.append(
            dict(kind=kind, id=key, name=title, defined=len(names), observed=len(sub))
        )

    for name, genes in pools.items():
        group("panel", name, name, genes)
    for label, x in cluster.groupby(cluster):
        if "Autophagy" not in label and label != "unassigned":
            group("module", label, label, x.index)
    if hashlib.sha256(GMT.read_bytes()).hexdigest() != GMT_HASH:
        raise ValueError("Reactome data changed: use the archived snapshot")
    paths = []
    with zipfile.ZipFile(GMT) as z:
        for line in z.read("ReactomePathways.gmt").decode("utf8").splitlines():
            title, key, *genes = line.split("\t")
            genes = set(genes) & set(index)
            if key.startswith("R-HSA-") and 10 <= len(genes) <= 500:
                group("Reactome", key, title, set(line.split("\t")[2:]))
                ids = split_idx.get_indexer(sorted(genes))
                ids = ids[ids >= 0]
                if len(ids) >= 5:
                    paths.append((key, ids))
    pathway_splits(paths, xi, yt, direct)
    for gene in index:
        out.append(dict(kind="gene", id=gene, name=gene, defined=1, observed=1))
    x = np.vstack([values, delta])
    table = pd.DataFrame(out)
    table["mean_difference"] = x.mean(1)
    table["n_negative"] = (x < 0).sum(1)
    table["n_positive"] = (x > 0).sum(1)
    table["p_model_sign"] = flip(x)
    table["q_all"] = bh(table.p_model_sign.values)
    table["q_family"] = table.groupby("kind").p_model_sign.transform(
        lambda s: bh(s.values)
    )
    save(table, "delta_tests")
    # Omnibus contrast: retain model-level correlations across genes.
    signs = np.array(list(itertools.product([-1, 1], repeat=8)))
    omni = []
    for label, members in pools.items():
        a = df.loc[index.intersection(members)].values
        stat = np.sqrt(((a @ signs.T / 8) ** 2).mean(0))
        omni.append(
            dict(
                pool=label,
                n=len(a),
                rms=stat[-1],
                p_model_sign=(stat >= stat[-1] - 1e-10).mean(),
            )
        )
    tab = pd.DataFrame(omni)
    tab["q_omnibus"] = bh(tab.p_model_sign)
    save(tab, "delta_omnibus")


def pathway_splits(paths, x, y, d):
    # Same 64 guide partitions for all pathway summaries. No iid p-values.
    rng = np.random.default_rng(SEED)
    pairs = np.array(list(itertools.combinations(range(4), 2)))
    choice = rng.integers(6, size=(64, len(d)))
    blocks = [z[:, pairs, :].mean(axis=2) for z in (x, y, d)]

    def norm(z):
        r = rankdata(z.reshape(64, -1), axis=1)
        r -= r.mean(1, keepdims=True)
        return r / np.linalg.norm(r, axis=1, keepdims=True)

    rows = []
    for key, ids in paths:
        k = choice[:, ids]
        a, b, e, f, g, h = [norm(z[ids, s]) for z in blocks for s in (k, 5 - k)]
        rows.append(
            dict(
                id=key,
                n=len(ids),
                delta=np.median((g * h).sum(1)),
                cross=np.median((a * f + b * e).sum(1) / 2),
                same=np.median((a * e + b * f).sum(1) / 2),
                ifng_self=np.median((a * b).sum(1)),
                tnfa_self=np.median((e * f).sum(1)),
            )
        )
    save(rows, "reactome_splits")


def plot():
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    f, axes = plt.subplots(1, 3, figsize=(14, 4.8))
    p = pd.read_csv(OUT / "p0_studies.csv").query("method=='Core'")
    names = {
        37732732: "HCT116",
        38091953: "Blood cancers (NK)",
        38355622: "H929",
        39592459: "CT2A",
        40929270: "MB49",
    }
    colors = ["#197789", "#ab6327", "#725c99", "#368653", "#be5778"]
    for ax, k, title in zip(
        axes,
        ["planned", "measured", "excess"],
        [
            "Per planned position",
            "Per measured position",
            "Above matched library baseline",
        ],
    ):
        for (s, d), color in zip(p.groupby("study"), colors):
            ax.plot(d.k, d[k], label=names[s], color=color, lw=1.4)
        mean = p.groupby("k")[k].mean()
        ax.plot(mean.index, mean, color="#16243b", lw=2.6, label="Study mean")
        ax.set(
            xlabel="Top K",
            xlim=(10, 500),
            ylim=(-0.15, 1.03),
            xticks=[10, 100, 200, 300, 400, 500],
        )
        ax.spines[["right", "top"]].set_visible(False)
        ax.axhline(0, color="grey", lw=0.6)
        ax.grid(axis="y", alpha=0.18)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_title(title, fontsize=12, pad=10)
    f.suptitle("Core ranking across five external studies", weight="bold", fontsize=15)
    f.legend(
        *axes[0].get_legend_handles_labels(), loc="lower center", ncol=6, frameon=False
    )
    f.tight_layout(rect=(0, 0.09, 1, 0.96))
    f.savefig(OUT / "p0_curves.png", dpi=170)
    plt.close(f)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    v.verify_symbol_inputs()
    B.p27.verify(B.p28.LOCK)
    B.p28.gate()
    disc = pd.read_csv(
        BASE / "discover_clean_parental.csv", index_col="gene"
    ).sort_index()
    with threadpool_limits(1):
        mat, arms, active, med, dm = primary(v.d1.load_data())
        print("Reconstructed 37 arms", flush=True)
        ranking(mat, arms, disc, external())
        plot()
        print("Ranking checks complete", flush=True)
        cytokines(c.read_sheets(), med, dm, disc, active)
        print("Paired and mixed-model checks complete", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, default=ROOT / "results/tables/v3_statistical_hardening"
    )
    parser.add_argument(
        "--gmt", type=Path, default=ROOT / "data_raw/reference/ReactomePathways.gmt.zip"
    )
    args = parser.parse_args()
    OUT, GMT = args.out, args.gmt
    if OUT.resolve() in (BASE.resolve(), c.OUT.resolve()):
        raise ValueError("Choose a separate output directory")
    run()
