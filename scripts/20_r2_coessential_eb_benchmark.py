"""R2 nested leave-study-out benchmark against the frozen CoEB protocol."""
from importlib import import_module
from warnings import filterwarnings

import numpy as np
import pandas as pd
from scipy import sparse, stats
from threadpoolctl import threadpool_limits

from immune_audit_common import POOL, ROOT, legacy
from router_stats import Fold, robust_z

graph_io = import_module("20a_build_coessential_graph")
d1 = import_module("17_diag_d1_variance_decomposition")
r1 = import_module("18_router_m1_gates_m2")
inference = import_module("18b_router_results")
OUT = graph_io.OUT
FIG = ROOT / "results/figures/r2_coeb"
GLOBAL = r1.GLOB
DEFAULT = "gls_k15_r15"
METRICS = ["top50_mean_z", "top50_hit_rate", "top50_backfire_rate", "auprc_z2", "u1", "u2"]
ENDPOINTS = [
    ("E1", "CoEB_Gated", GLOBAL),
    ("E2_self", "CoEB", "Self_Adaptive_EB"),
    ("E2_permuted", "CoEB", "CoEB_Permuted_W"),
]
EXT = (
    ("Frangieh_Human_TIL_Mean", "Frangieh2021_TIL_", ["1to1_vs_Ctrl", "2to1_vs_Ctrl", "4to1_vs_Ctrl"], "CTL_Coculture", -1.5, 20),
    ("Frangieh_Human_TIL_4to1", "Frangieh2021_TIL_", ["4to1_vs_Ctrl"], "CTL_Coculture", -1.5, 20),
    ("Frangieh_Human_IFNg", "Frangieh2021_", ["IFNg_vs_Ctrl"], "Cytokine_IFNg", -1.5, 20),
    ("Ramos2023_BALL_CART_InVitro", "Ramos2023_CART_", ["InVitro_1to2", "InVitro_1to10"], "CAR-T_Coculture", -2, 30),
    ("Ramos2023_BALL_CART_InVivo", "Ramos2023_CART_", ["InVivo_SP", "InVivo_BM10m", "InVivo_BM15m"], "CAR-T_Coculture", -2, 30),
    ("Martin2021_4T1_WTvsSCID", "Martin2021_InVivo_", ["4T1_WTvsSCID"], "InVivo_WT_Immune", -2, 50),
    ("Martin2021_CT26_WTvsSCID", "Martin2021_InVivo_", ["CT26_WTvsSCID"], "InVivo_WT_Immune", -2, 50),
)


def load_graphs(genes):
    keys = [f"gls_k{k}_r{int(r*100)}" for k in graph_io.K_VALUES for r in graph_io.R_VALUES]
    source_genes = pd.read_csv(graph_io.DIR / "r2_graph_genes.csv").gene
    ordering = genes.get_indexer(source_genes)
    assert (ordering >= 0).all() and source_genes.is_unique
    shape = (len(genes), len(genes))
    graphs = {}
    for key in [*keys, "raw_k15_r15", "corum"]:
        x = sparse.load_npz(graph_io.DIR / f"r2_{key}.npz").tocoo()
        # Some legacy residual vectors contain DepMap-only indices with no screen scores.
        graphs[key] = sparse.csr_matrix((x.data, (ordering[x.row], ordering[x.col])), shape=shape)
    rng = np.random.default_rng(r1.SEED)
    for j in range(1, 11):
        order = rng.permutation(len(source_genes))
        perm = np.arange(len(genes))
        perm[ordering] = ordering[order]
        graphs[f"permutation_{j:02}"] = graphs[DEFAULT][perm, :][:, perm]
    return graphs


def nested_features(ctx, full_delta):
    """Outer delta followed by inner out-of-study deltas and validation residuals."""
    present = ctx.contexts
    target_bits = [1 << i for i in range(len(ctx.studies)) if (1 << i) & ctx.context_mask[ctx.target]]
    deltas, truths = [full_delta], []
    if len(target_bits) >= 2:
        for bit in target_bits:
            mask = ctx.full ^ bit
            arm_means = []
            for c in present:
                groups = [v for (context, b), v in ctx.arms.items() if context == c and (b & mask)]
                if groups:
                    arm_means.append(robust_z(np.nanmean(np.concatenate(groups), axis=0)))
            g = robust_z(np.nanmean(arm_means, axis=0))[ctx.eligible]
            t = ctx.context(ctx.target, mask & ctx.context_mask[ctx.target])[0][ctx.eligible]
            deltas.append(t - g)
            truths.append(np.clip(ctx.units[ctx.target, bit][ctx.eligible], -10, 10) - g)
    residuals = np.column_stack(truths) if truths else np.empty((len(full_delta), 0))
    return np.column_stack(deltas), residuals, len(target_bits)


def bounded_ridge(near, residual, response, n_studies):
    obs = np.isfinite(response) & np.isfinite(residual) & np.isfinite(near)
    if not obs.any():
        return np.zeros(2), 0
    x, y, z = near[obs], residual[obs], response[obs]
    penalty = .01 * len(z) * n_studies  # scale the protocol objective by n_studies
    xx, yy, xy = x @ x + penalty, y @ y + penalty, x @ y
    rhs = np.array([x @ z, y @ z])
    gram = np.array([[xx, xy], [xy, yy]])
    free = np.linalg.solve(gram, rhs)
    if ((free >= 0) & (free <= 1)).all():
        return free, len(z)
    # The remaining optima lie on one of the four closed box edges.
    points = np.array([[fixed, np.clip((rhs[1]-xy*fixed)/yy, 0, 1)] for fixed in (0, 1)] +
                      [[np.clip((rhs[0]-xy*fixed)/xx, 0, 1), fixed] for fixed in (0, 1)])
    return points[np.argmin(((points @ gram)*points).sum(axis=1)-2*(points @ rhs))], len(z)


def calculate(graph, shifts, response, n_studies, include, can_score):
    obs = np.isfinite(shifts) & include[:, None]
    if graph is None:
        near = np.zeros_like(shifts)
    else:
        denom = graph @ obs.astype(float)
        sums = graph @ np.where(obs, shifts, 0)
        near = np.divide(sums, denom, out=np.zeros_like(sums), where=denom > 0)
    remainder = shifts - near
    rho, n = np.nan, 0
    if n_studies >= 2:
        fit, n = bounded_ridge(near[:, 1:], remainder[:, 1:],
                               np.where(include[:, None], response, np.nan), n_studies)
        alpha, beta = fit
    elif graph is None:
        alpha = beta = 0.
    else:
        i = can_score & include & obs[:, 0]
        if i.sum() >= 2 and np.ptp(near[i, 0]) > 0 and np.ptp(shifts[i, 0]) > 0:
            rho = np.corrcoef(shifts[i, 0], near[i, 0])[0, 1]
        alpha = float(np.clip(rho, 0, .5)) if np.isfinite(rho) else 0.
        beta = alpha / 2
    return (alpha, beta, rho, n), near[:,0], remainder[:,0]


def context_inputs(train, mat, eligible, context):
    model = Fold(train, mat.to_numpy().T, eligible, context)
    _, _, pred, _, comparable = model.fit(model.full, score=True)
    features = nested_features(model, pred["Context_Matched"] - pred[GLOBAL])
    model.clear()
    return features, comparable


def predictions(train, mat, eligible, context, graphs, scopes, sensitivity):
    model = Fold(train, mat.to_numpy().T, eligible, context)
    tier, _, pred, _, comparable = model.fit(model.full, score=True, resolve=True)
    rra = legacy.kolde_rra_score(mat[train.key]).to_numpy()[eligible]
    pool = comparable & np.all(np.isfinite(list(pred.values())), axis=0) & np.isfinite(rra)
    g, t = pred[GLOBAL], pred["Context_Matched"]
    shifts, resp, nc = nested_features(model, t-g)
    other = robust_z(np.nanmean([robust_z(np.nanmean(mat[k.key].to_numpy(), axis=1))
                               for c,k in train.groupby("context") if c != context], axis=0))[eligible]
    model.clear()
    alternatives = []
    if nc == 1:
        for c, k in train.groupby("context"):
            if c != context and k.study.nunique() >= 2:
                features, mask = context_inputs(train, mat, eligible, c)
                alternatives.append((features, mask))

    base = {GLOBAL: g, "Fixed_EB": pred["Fixed_EB"], "Router_conservative": pred["Router_conservative"],
            "Standard_Kolde_RRA": rra}
    outputs, settings, sensitivity_pred, permutation_pred = {}, [], {}, {}
    for name, include in scopes.items():
        scores = base.copy()
        perm_scores = []
        named_graphs = {DEFAULT: graphs[DEFAULT], "self": None}
        named_graphs.update({k: graph for k, graph in graphs.items() if k.startswith("permutation_") or
                             (sensitivity and name == "all_genes")})
        for key, graph in named_graphs.items():
            (alpha, beta, rho, n), near, rem = calculate(graph, shifts, resp, nc, include, pool)
            if nc == 1 and key == "self" and alternatives:
                beta = .5 * np.mean([calculate(None, *f, include, mask)[0][1] for f, mask in alternatives])
            score = g + alpha*near + beta*rem
            gated = np.where(tier >= 2, np.maximum(score, np.maximum(g,t)), score)
            settings.append(dict(scope=name, graph=key, alpha=alpha, beta=beta, rho=rho, n_inner_obs=n,
                                 n_target_studies=nc, fit_rule="inner_loso" if nc >= 2 else
                                 ("cross_context_self" if key=="self" else "single_context_correlation")))
            if key == DEFAULT:
                scores.update(CoEB=score, CoEB_Gated=gated)
                if sensitivity and name == "all_genes":
                    if alternatives:
                        a, b = .5*np.mean([calculate(graph, *f, include, mask)[0][:2]
                                          for f,mask in alternatives], axis=0)
                        alt = g+a*near+b*rem
                    else:
                        a,b,alt = alpha,beta,score
                    settings.append(dict(scope=name, graph="fallback_cross_context", alpha=a, beta=b,
                                         rho=np.nan, n_inner_obs=n, n_target_studies=nc,
                                         fit_rule="cross_context_mean" if alternatives else "inner_loso"))
                    sensitivity_pred["fallback_cross_context"] = (alt, np.where(tier>=2,np.maximum(alt,np.maximum(g,t)),alt))
            elif key == "self":
                scores["Self_Adaptive_EB"] = score
            elif key.startswith("permutation_"):
                perm_scores.append(score)
                if name == "all_genes":
                    permutation_pred[key] = score
            if sensitivity and name == "all_genes" and not key.startswith("permutation_") and key != "self":
                sensitivity_pred[key] = (score, gated)
        scores["CoEB_Permuted_W"] = np.mean(perm_scores, axis=0)
        outputs[name] = scores
    return outputs, pool, np.abs(t-other), nc, settings, sensitivity_pred, permutation_pred


def evaluate_external(name, ids, train_context, cutoff, top_k, mat, arms, genes, eligible, graphs, include, qc, wide):
    meta = qc.loc[ids]
    assert meta.qc_tier.eq("TARGETED_VALIDATION_PANEL").all()
    assert meta.study_id.nunique() == meta.refined_context.nunique() == 1
    study, measured = meta.study_id.iloc[0], meta.refined_context.iloc[0]
    models = set(meta.cell_line.map(legacy.canonical_model_key))
    tr = arms[arms.context.isin(POOL) & arms.study.ne(study) & ~arms.model.isin(models)]
    assert study not in set(tr.study) and models.isdisjoint(tr.model)
    results, pool, _, nc, *_ = predictions(tr, mat, eligible, train_context, graphs, {"all_genes":include}, False)
    y = d1.z(wide[ids].mean(axis=1)).reindex(genes).to_numpy()
    shared = pool & np.isfinite(y)
    rows = []
    for method, score in results["all_genes"].items():
        order = np.flatnonzero(shared)
        top = order[np.argsort(score[order], kind="stable")[:top_k]]
        a = y[top]
        rows.append(dict(panel=name, study=study, actual_context=measured, training_context=train_context,
                         method=method, n_shared=int(shared.sum()), n_top=len(top), n_target_studies=nc,
                         n_train_arms=len(tr), excluded_models="|".join(sorted(models)), hit_threshold=cutoff,
                         group_z=a.mean(), hit_rate=(a<=cutoff).mean(), backfire_rate=(a>=2).mean(),
                         spearman=stats.spearmanr(y[shared],score[shared]).statistic,
                         auprc=legacy.compute_auprc((y[shared]<=cutoff).astype(int),-score[shared])))
    return rows


def effect(d):
    d = d.dropna()
    lo, hi = inference.interval(d) if len(d) else (np.nan, np.nan)
    return dict(n_studies=len(d), difference=d.mean(), ci_low=lo, ci_high=hi,
                p=inference.signed_rank(d,"less"), wins=int(d.lt(0).sum()))


def paired(arms):
    def summary(frame, key):
        stats_rows = []
        for labels, sub in frame.groupby(key, sort=False):
            z = sub.groupby(["study","method"]).top50_mean_z.mean().unstack()
            rows = [dict(**dict(zip(key, labels)), endpoint=e, method=m, comparison=b,
                         **effect(z[m]-z[b])) for e,m,b in ENDPOINTS]
            order = np.argsort([r["p"] for r in rows])
            adjusted = np.minimum(1, np.maximum.accumulate([rows[j]["p"]*(len(rows)-i) for i,j in enumerate(order)]))
            for j,p in zip(order,adjusted):
                rows[j]["p_holm"] = p
            stats_rows.extend(rows)
        return pd.DataFrame(stats_rows)
    return pd.concat([
        summary(arms.assign(calibration="all_folds"), ["fold","scope","calibration"]),
        summary(arms[arms.n_target_studies.ge(2)].assign(calibration="inner_loso_only"), ["fold","scope","calibration"]),
    ],ignore_index=True)


def benchmark():
    mat, arms, med = d1.build_arm_matrix()
    genes = med[med.gt(-.6)].index.intersection(mat.index)
    eligible = mat.index.get_indexer(genes)
    graphs = load_graphs(genes)
    mhc = genes.isin(d1.MHC_IFN)
    gpi = genes.isin(pd.read_csv(d1.GPI).gene)
    scopes = {"all_genes": np.ones(len(genes),bool), "excl_mhc_ifn": ~mhc, "excl_mhc_ifn_gpi": ~(mhc|gpi)}
    folds = pd.read_csv(ROOT / "results/tables/december_audit/m2_training.csv")
    assert folds.groupby("fold").arm.nunique().to_dict() == {"strict":38,"study_only":38}
    assert not folds.duplicated(["fold","arm"]).any()
    out, weights, high, grid, perms = [], [], [], [], []
    for i, r in enumerate(folds.itertuples(index=False),1):
        train = arms[arms.context.isin(POOL) & arms.study.ne(r.study)]
        if r.fold == "strict":
            train = train[train.model.ne(r.model)]
            assert r.model not in set(train.model)
        assert r.study not in set(train.study)
        assert set(train.key) == set(r.train_ids.split("|"))
        ps, pool, conflict, nc, ws, sensitivities, perm = predictions(train, mat, eligible, r.context, graphs, scopes,
                                                                    r.fold=="strict")
        y = mat[r.arm].to_numpy()[eligible]
        meta = dict(fold=r.fold, arm=r.arm, study=r.study, context=r.context, model=r.model, n_target_studies=nc)
        for name, p in ps.items():
            for method, score in p.items():
                out.append(dict(**meta, scope=name, method=method, **r1.ranking(score,y,pool & scopes[name])))
        weights.extend(dict(fold=r.fold, arm=r.arm, study=r.study, context=r.context, model=r.model, **w) for w in ws)
        selectors = np.flatnonzero(pool & np.isfinite(conflict))
        idx = selectors[np.argsort(-conflict[selectors],kind="stable")[:500]]
        hp = np.zeros(len(genes),bool)
        hp[idx] = True
        observed = hp & np.isfinite(y)
        for method in (GLOBAL, "CoEB", "Self_Adaptive_EB", "CoEB_Permuted_W"):
            score = ps["all_genes"][method]
            high.append(dict(**meta,method=method, spearman=stats.spearmanr(score[observed],y[observed]).statistic,
                             **r1.ranking(score,y,hp)))
        for name, (coeb, gated) in sensitivities.items():
            for method, score in [("CoEB",coeb), ("CoEB_Gated",gated)]:
                grid.append(dict(**meta, graph=name, method=method, **r1.ranking(score,y,pool)))
        for name, score in perm.items():
            perms.append(dict(**meta, graph=name, **r1.ranking(score,y,pool)))
        if i%10==0:
            print(f"Completed {i}/{len(folds)} folds",flush=True)

    result = pd.DataFrame(out)
    comparators = [GLOBAL, "Fixed_EB", "Router_conservative", "Standard_Kolde_RRA"]
    old = pd.read_csv(r1.OUT / "r1_arms.csv").query("evaluation=='train_selected'")
    match = result.query("scope=='all_genes' and method in @comparators").merge(
        old, on=["fold","arm","method"], validate="one_to_one", suffixes=("","_r1"))
    assert len(match)==76*len(comparators)
    for col in ("n_pool","n_top_observed",*METRICS):
        np.testing.assert_allclose(match[col], match[col+"_r1"], rtol=0, atol=1e-13)
    print(f"Matched all {len(match)} frozen R1 baseline arm/method rows.",flush=True)
    e = paired(result)
    studies = result.groupby(["fold","scope","study","method"])[METRICS].mean().reset_index()
    ww, hh, gg = map(pd.DataFrame,(weights,high,grid))
    context = result.groupby(["fold","scope","context","study","method"])[METRICS].mean().reset_index()
    qc = pd.read_csv(ROOT / "results/tables/module1/m1_screen_qc_audit_102.csv").set_index("screen_id")
    ids = [prefix+s for _,prefix,suffixes,*_ in EXT for s in suffixes]
    wide = pd.read_parquet(graph_io.SCREEN, columns=sorted(set(ids)))
    ext = []
    for name,prefix,suffix,ctx,cutoff,k in EXT:
        ext.extend(evaluate_external(name,[prefix+s for s in suffix],ctx,cutoff,k,mat,arms,genes,eligible, graphs,
                                     scopes["all_genes"],qc,wide))
    return {
        "arms":result, "study_means":studies, "endpoints":e, "learned_weights":ww,
        "non_mhc_sensitivity":e[e.scope.ne("all_genes")], "top500_pool":hh,
        "context_summary":context, "prior_sensitivity_arms":gg, "permutations":pd.DataFrame(perms),
        "external":pd.DataFrame(ext),
    }


def extra_summaries(tables):
    a = tables["arms"].query("fold=='strict' and scope=='all_genes'")
    base = a[a.method.eq(GLOBAL)].set_index("arm").top50_mean_z
    rows = []
    for (name,method), sub in tables["prior_sensitivity_arms"].groupby(["graph","method"]):
        d = (sub.top50_mean_z-sub.arm.map(base)).groupby(sub.study).mean()
        rows.append(dict(graph=name,method=method,**effect(d)))
    tables["prior_sensitivity"] = pd.DataFrame(rows)
    rows = []
    for fold, sub in tables["top500_pool"].groupby("fold"):
        means = sub.groupby(["study","method"])[["top50_mean_z","top50_backfire_rate","spearman"]].mean()
        for metric in means:
            w = means[metric].unstack()
            for comparison in (GLOBAL, "Self_Adaptive_EB", "CoEB_Permuted_W"):
                d = w.CoEB-w[comparison]
                res = effect(-d) if metric=="spearman" else effect(d)
                if metric=="spearman":
                    res.update(difference=d.mean(),ci_low=-res["ci_high"],ci_high=-res["ci_low"])
                rows.append(dict(fold=fold,metric=metric,comparison=comparison,coeb_mean=w.CoEB.mean(),
                                 baseline_mean=w[comparison].mean(),
                                 analysis="prespecified" if comparison==GLOBAL else "post_hoc", **res))
    tables["top500_summary"] = pd.DataFrame(rows)


def plot(tables):
    import matplotlib.pyplot as plt

    fig,(a,b,c) = plt.subplots(1,3,figsize=(13,4.6),layout="constrained")
    e = tables["endpoints"].query("fold=='strict' and scope=='all_genes' and calibration=='all_folds'")
    p = e.difference.to_numpy()
    a.errorbar(p,range(3),xerr=[p-e.ci_low,e.ci_high-p],fmt="o",color="#126661",capsize=4)
    a.set(yticks=range(3),yticklabels=["Gated − Global","CoEB − Self-adaptive","CoEB − Shuffled"],
          xlabel="Top-50 mean Z difference",title="A  Prespecified tests")
    a.axvline(0,color="#7d8993",lw=1,ls="--")
    a.invert_yaxis()
    labels = ["CAR-T","CTL","IFN-γ","In vivo immune","NK"]
    ctx = ["CAR-T_Coculture","CTL_Coculture","Cytokine_IFNg","InVivo_WT_Immune","NK_Coculture"]
    w = tables["learned_weights"].query("fold=='strict' and scope=='all_genes' and graph==@DEFAULT")
    for i, name in enumerate(ctx):
        ss = w[w.context.eq(name)]
        b.scatter(ss.alpha,np.full(len(ss),i-.13),color="#216e82",s=18,alpha=.52,label="Neighbor α" if not i else None)
        b.scatter(ss.beta,np.full(len(ss),i+.13),color="#bf772d",s=18,alpha=.52,label="Residual β" if not i else None)
    b.set(yticks=range(5),yticklabels=labels,xlabel="Weight learned in training",title="B  Context adaptation",xlim=(-.025,1.025))
    b.invert_yaxis()
    b.legend(frameon=False,fontsize=8)
    s = tables["external"].pivot(index="panel",columns="method",values="group_z")
    d = s.CoEB_Gated-s[GLOBAL]
    c.barh(range(len(d)),d,color=np.where(d<0,"#126661","#bb8356"))
    c.set(yticks=range(len(d)),yticklabels=[k.replace("Frangieh_Human_","Frangieh ").replace("Ramos2023_BALL_CART_","Ramos ").replace("Martin2021_","Martin ") for k in d.index],
          xlabel="Gated − Global mean Z",title="C  External panels")
    c.axvline(0,color="#7d8993",lw=1,ls="--")
    c.invert_yaxis()
    for ax in (a,b,c):
        ax.spines[["top","right"]].set_visible(False)
    FIG.mkdir(parents=True,exist_ok=True)
    for ext in ("png","pdf"):
        fig.savefig(FIG / f"r2_coeb_benchmark.{ext}", dpi=195)
    plt.close(fig)


def main():
    filterwarnings("ignore",message="Mean of empty slice")
    tables = benchmark()
    extra_summaries(tables)
    for name, frame in tables.items():
        frame.to_csv(OUT / f"r2_{name}.csv",index=False,encoding="utf-8-sig")
    plot(tables)
    print(tables["endpoints"].query("scope=='all_genes' and calibration=='all_folds'").to_string(index=False))


if __name__=="__main__":
    with threadpool_limits(limits=1,user_api="blas"):
        main()
