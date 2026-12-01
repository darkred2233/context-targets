"""Audit five-context flips before and after expansion, with within-study controls."""

from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from immune_audit_common import FIVE, OUT, z, save, load_data, legacy


def pair(x, y, t):
    return ((x <= -t) & (y >= t)) | ((x >= t) & (y <= -t))


def atlas(meta, adj):
    arms = {}
    for (c, st, model, control), g in meta.groupby(
        ["refined_context", "study_id", "cell_line", "control_arm"]
    ):
        arms[c, st, model, control] = adj[g.screen_id].mean(axis=1)
    a = pd.DataFrame(arms)
    return a.T.groupby(level=0).mean().T.apply(z)


def run(base):
    prefix = "uniform_qc_" if base == "uniform_qc" else "baseline_" if base else ""

    def out(data, name):
        save(data, prefix + "m1_" + name + ".csv")

    raw, meta, med, dm = load_data(base)
    adjusted = {}
    audit = []
    for sid in raw:
        adjusted[sid], slope, r = legacy.resid_intrinsic(raw[sid].dropna(), dm)
        audit.append(dict(screen=sid, slope=slope, correlation=r))
    adj = pd.DataFrame(adjusted)
    out(audit, "deconf")
    core = meta[meta.qc_tier.eq("CORE_GENOMEWIDE")]
    ctx = atlas(core, adj)
    full = ctx[FIVE].dropna(thresh=3)
    old = atlas(core, raw)[FIVE].dropna(thresh=3)
    rng = np.random.default_rng(20261201)
    rates = []
    draws = []
    results = {}
    for typ, table in [
        ("legacy_raw", old),
        ("all", full),
        ("non_pan", full.loc[~med.reindex(full.index).le(-0.6)]),
    ]:
        for t in [2.0, 2.5]:
            obs = int(((table.min(axis=1) <= -t) & (table.max(axis=1) >= t)).sum())
            active = int((table.abs().max(axis=1) >= t).sum())
            rec = dict(
                universe=typ,
                t=t,
                genes=len(table),
                active=active,
                observed=obs,
                rate=obs / active,
                missing_depmap=med.reindex(table.index).isna().sum(),
            )
            if typ != "legacy_raw":
                v = table.to_numpy()
                null = []
                # Permute finite values within each column, preserving per-gene measurement eligibility.
                masks = [np.isfinite(col) for col in v.T]
                for j in range(1000):
                    lo = np.zeros(len(v), bool)
                    hi = lo.copy()
                    for col, mask in zip(v.T, masks):
                        vals = rng.permutation(col[mask])
                        lo[mask] |= vals <= -t
                        hi[mask] |= vals >= t
                    null.append((lo & hi).sum())
                rec.update(
                    median=np.median(null),
                    null025=np.quantile(null, 0.025),
                    null975=np.quantile(null, 0.975),
                    efdr=np.median(null) / obs,
                    p=(1 + np.sum(np.array(null) >= obs)) / 1001,
                )
                draws.extend(
                    dict(universe=typ, t=t, draw=i, count=n) for i, n in enumerate(null)
                )
                results[typ, t] = rec
            rates.append(rec)
    out(rates, "null")
    out(draws, "permutations")
    t = 2.5 if results["non_pan", 2.0]["efdr"] > 0.25 else 2.0
    main = full.loc[~med.reindex(full.index).le(-0.6)]
    flips = main[(main.min(axis=1) <= -t) & (main.max(axis=1) >= t)].copy()
    flips["range"] = flips.max(axis=1) - flips.min(axis=1)
    flips.sort_values("range", ascending=False).rename_axis("gene").to_csv(
        OUT / (prefix + "m1_flip_genes.csv")
    )
    meta = meta.set_index("screen_id", drop=False)
    index = main.index

    def study(st, c, model=None, panel=False, wt=False):
        sub = meta[meta.study_id.str.startswith(st) & meta.refined_context.eq(c)]
        sub = sub[
            sub.qc_tier.eq("MECHANISTIC_NKDEP_PANEL" if panel else "CORE_GENOMEWIDE")
        ]
        if model:
            sub = sub[sub.model_key.eq(model)]
        if wt:
            sub = sub[~sub.control_arm.str.contains("Mutation:", na=False)]
        return sub

    def pool(ids):
        return z(adj[list(ids)].mean(axis=1))

    ctl, nk, inv, cart = (
        "CTL_Coculture",
        "NK_Coculture",
        "InVivo_ICB",
        "CAR-T_Coculture",
    )
    splits = []
    crosses = [(ctl, inv), (ctl, nk), (cart, ctl)]
    for label, context, repeat in [
        ("Lawson", ctl, 100),
        ("Dubrot", inv, 100),
        ("Sheffer", nk, 3),
        ("Pech", nk, 1),
    ]:
        g = study(label, context)
        v = (
            [pool(x.screen_id) for _, x in g.groupby("model_key")]
            if label != "Pech"
            else [pool([sid]) for sid in g.screen_id]
        )
        v = pd.concat(v, axis=1)
        n = v.shape[1]
        if n < 2:
            continue
        ss = (
            [rng.permutation(n) for _ in range(repeat)]
            if repeat == 100
            else list(combinations(range(n), 2))
        )
        for j, inds in enumerate(ss):
            a, b = (
                (inds[: n // 2], inds[n // 2 :])
                if repeat == 100
                else ([inds[0]], [inds[1]])
            )
            x = z(v.iloc[:, list(a)].mean(axis=1)).reindex(index)
            y = z(v.iloc[:, list(b)].mean(axis=1)).reindex(index)
            for th in [2, 2.5]:
                for c1, c2 in crosses:
                    if context not in [c1, c2]:
                        continue
                    common = pd.concat(
                        [x, y, ctx[c1], ctx[c2]], axis=1, join="inner"
                    ).dropna()
                    aa, bb, cc, dd = common.to_numpy().T
                    inside = pair(aa, bb, th)
                    outside = pair(cc, dd, th)
                    u = sum(outside & ~inside)
                    v0 = sum(inside & ~outside)
                    splits.append(
                        dict(
                            study=label,
                            split=j,
                            pair=c1 + " / " + c2,
                            t=th,
                            n=len(aa),
                            within=inside.mean(),
                            cross=outside.mean(),
                            ratio=(
                                outside.mean() / inside.mean()
                                if inside.any()
                                else np.nan
                            ),
                            discordant_cross=u,
                            discordant_within=v0,
                            paired_p=(
                                binomtest(u, u + v0, 0.5, alternative="greater").pvalue
                                if u + v0
                                else 1.0
                            ),
                        )
                    )
    out(splits, "split_pairs")
    configs = [
        ("Lawson", "renca", x, y)
        for x, y in combinations([ctl, "Cytokine_IFNg", "Cytokine_TNFa"], 2)
    ]
    configs += [("Zhang", "d10", ctl, nk), ("Freeman", "b16", "Cytokine_IFNg", nk)] + [
        ("Dubrot", m, inv, "InVivo_ICB_NKDepleted") for m in ["ct26", "kpc"]
    ]
    rows = []
    flags = {}
    reg = []
    depletion = []
    signflags = {}
    signs = []
    perm_inputs = {}
    for st, m, c1, c2 in configs:
        panel = st == "Dubrot"
        x = pool(study(st, c1, m, panel, wt=True).screen_id)
        y = pool(study(st, c2, m, panel, wt=True).screen_id)
        if panel:
            ref = ctx[inv].reindex(flips.index)
            frame = pd.DataFrame(
                {
                    "intact_atlas": ref,
                    "intact": x.reindex(ref.index),
                    "depleted": y.reindex(ref.index),
                }
            ).dropna()
            frame["model"] = m
            frame["discovery_extreme"] = frame.intact_atlas.abs() >= t
            frame["intact_direction_matches"] = np.sign(frame.intact) == np.sign(
                frame.intact_atlas
            )
            frame["depletion_shifts_against_discovery"] = (
                frame.depleted - frame.intact
            ) * np.sign(frame.intact_atlas) < 0
            frame["opposite_thresholds"] = pair(frame.intact, frame.depleted, t)
            depletion.extend(frame.rename_axis("gene").reset_index().to_dict("records"))
        for gene in [
            "B2M",
            "H2-K1",
            "H2-D1",
            "TAP1",
            "TAP2",
            "IFNGR1",
            "JAK1",
            "STAT1",
        ]:
            reg.append(
                dict(
                    study=st,
                    model=m,
                    c1=c1,
                    c2=c2,
                    gene=gene,
                    x=x.get(gene),
                    y=y.get(gene),
                )
            )
        for mode in ["internal", "leave_pair_study_out"]:
            ref = (
                ctx
                if mode == "internal"
                else atlas(core[~core.study_id.str.startswith(st)], adj)
            )
            # NK depletion is only measured in this panel. No independent NK-depleted atlas exists.
            if c1 not in ref or c2 not in ref:
                continue
            target = (
                flips.index
                if mode == "internal"
                else ref.reindex(columns=FIVE)
                .dropna(thresh=3)
                .loc[lambda a: (a.min(axis=1) <= -t) & (a.max(axis=1) >= t)]
                .index.intersection(main.index)
            )
            a = pd.concat([ref[c1], ref[c2], x, y], axis=1).reindex(target).dropna()
            if a.empty:
                continue
            r1, r2, xx, yy = a.to_numpy().T
            eligible = pair(r1, r2, t)
            matched = eligible & pair(xx, yy, t) & (np.sign(xx) == np.sign(r1))
            rows.append(
                dict(
                    mode=mode,
                    study=st,
                    model=m,
                    c1=c1,
                    c2=c2,
                    measured=len(a),
                    eligible=eligible.sum(),
                    replicated=matched.sum(),
                    t=t,
                )
            )
            direction = (
                eligible & (np.sign(xx) == np.sign(r1)) & (np.sign(yy) == np.sign(r2))
            )
            es, hs = signflags.setdefault(mode, (set(), set()))
            es.update(a.index[eligible])
            hs.update(a.index[direction])
            signs.append(
                dict(
                    mode=mode,
                    study=st,
                    model=m,
                    c1=c1,
                    c2=c2,
                    eligible=eligible.sum(),
                    replicated=direction.sum(),
                )
            )
            perm_inputs.setdefault(mode, []).append(
                (
                    a.index[eligible],
                    np.sign(r1[eligible]),
                    np.sign(r2[eligible]),
                    np.sign(xx[eligible]),
                    np.sign(yy[eligible]),
                )
            )
            e, h = flags.setdefault(mode, (set(), set()))
            e.update(a.index[eligible])
            h.update(a.index[matched])
    for mode, (eligible, hits) in flags.items():
        denom = set(flips.index) if mode == "internal" else eligible
        rows.append(
            dict(
                mode=mode,
                study="ANY",
                eligible=len(eligible),
                measured=len(denom),
                replicated=len(hits),
                t=t,
                rate=len(hits) / len(denom) if denom else np.nan,
                p25=(
                    binomtest(len(hits), len(denom), 0.25, alternative="greater").pvalue
                    if denom
                    else np.nan
                ),
            )
        )
    for mode, (eligible, hits) in signflags.items():
        denom = set(flips.index) if mode == "internal" else eligible
        # Permute paired validation scores together within each comparison. Union across comparisons
        # explicitly includes multiple chances per gene; pairs from the same study are dependent.
        null = []
        for j in range(1000):
            hh = set()
            for idx, r1, r2, xx, yy in perm_inputs[mode]:
                ix = rng.permutation(len(idx))
                hh.update(idx[(xx[ix] == r1) & (yy[ix] == r2)])
            null.append(len(hh))
        signs.append(
            dict(
                mode=mode,
                study="ANY",
                eligible=len(eligible),
                replicated=len(hits),
                denominator=len(denom),
                rate=len(hits) / len(denom) if denom else np.nan,
                p25=(
                    binomtest(len(hits), len(denom), 0.25, alternative="greater").pvalue
                    if denom
                    else np.nan
                ),
                perm_median=np.median(null),
                p_perm=(1 + sum(i >= len(hits) for i in null)) / 1001,
            )
        )
    out(depletion, "depletion")
    out(signs, "direction")
    out(rows, "replication")
    out(reg, "mechanism_pairs")
    gpi = ["GPAA1", "PIGS", "PIGW", "PIGK", "PIGT", "PIGU"]
    g = core[
        core.refined_context.isin([ctl, cart])
        & core.study_id.str.match("Hagel|Larson|Wang|Lawson|Zhang")
    ]
    out(
        [
            dict(study=s, model=m, gene=gene, z=val)
            for (s, m), grp in g.groupby(["study_id", "model_key"])
            for gene, val in pool(grp.screen_id).reindex(gpi).items()
        ],
        "gpi",
    )


if __name__ == "__main__":
    import sys

    for base in (["uniform_qc"] if "--uniform-qc" in sys.argv else [True, False]):
        run(base)
