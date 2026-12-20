"""How much of the perturbation readout follows from the way NV-Rep builds its embedding?

NV-Rep embeds a cell as the expression-weighted mean of the gene vectors of its top-K expressed genes, so a
first-order expansion predicts the movement of a knocked-out gene in closed form:
    dE = (1 / S) * sum_g dw_g * (v_g - E),  shift ~ dE . a
with w the top-K expression weights, S their sum, v the gene vectors and a the direction in embedding space that
the projection head maps onto the susceptible-to-resilient axis (estimated by ridge regression across cells).
Three predictors are compared with the measured genome-wide screen:
    direct      only the knocked-out gene's own weight changes
    propagated  the co-varying genes change as in the screen
    two-term    mean expression of the gene times the alignment of its gene vector with the axis
Writes decompose.csv, decompose_stats.txt."""
import os, sys, numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import cross_val_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]; sys.path.insert(0, HERE)
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])

E1 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K); E2 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K, exclude=hk)
EC = np.hstack([E1, E2])
A_, R2 = [], []
for s in SEEDS:
    Z, f = train_module_fn(E1, E2, sub, all_idx, s)
    ax = Z[~is_sus].mean(0) - Z[is_sus].mean(0)
    t = (Z @ ax) / (ax @ ax)
    al = np.logspace(-4, 4, 25)
    pipe = make_pipeline(StandardScaler(), RidgeCV(alphas=al))
    cv = cross_val_score(make_pipeline(StandardScaler(), RidgeCV(alphas=al)), EC, t, cv=5, scoring="r2").mean()
    pipe.fit(EC, t)
    sc = pipe.named_steps["standardscaler"]
    A_.append(pipe.named_steps["ridgecv"].coef_ / sc.scale_); R2.append(cv)
a = np.mean(A_, 0)
a1, a2 = a[:E1.shape[1]], a[E1.shape[1]:]

# top-K membership and weights of the target cells, for both views
vecid = np.array([G.GIDX.get(g.upper(), -1) for g in genes])
def topk_w(cells, exclude=None):
    ok = np.ones(len(genes), bool) if exclude is None else ~exclude
    Wt = np.zeros((len(cells), len(genes)), np.float32)
    for i, c in enumerate(cells):
        v = Ld[c].copy(); v[~ok] = 0
        o = np.argpartition(-v, K)[:K]; o = o[v[o] > 0]
        o = o[vecid[o] >= 0]
        Wt[i, o] = v[o]
    return Wt
W1, W2 = topk_w(tgt), topk_w(tgt, hk)
S1, S2 = W1.sum(1), W2.sum(1)
V = np.zeros((len(genes), G.GV.shape[1]), np.float32)
V[vecid >= 0] = G.GV[vecid[vecid >= 0]]
Va1, Va2 = V @ a1, V @ a2                      # alignment of each gene vector with the axis, per view
E1t, E2t = E1[tgt], E2[tgt]
Ea1, Ea2 = E1t @ a1, E2t @ a2                  # each cell's own position

S = pd.read_csv(os.path.join(HERE, "screen_all.csv"))
S = S[S.gene.isin(set(genes))].copy()
gidx = {g: i for i, g in enumerate(genes)}
mu_t = Ld[tgt].mean(0)

pred_d, pred_p, pred_2 = [], [], []
for g in S.gene.values:
    j = gidx[g]
    dj = -Ld[tgt, j]
    keep, beta = propagate(j)
    c1 = (W1[:, j] > 0) * dj * (Va1[j] - Ea1) / S1
    c2 = (W2[:, j] > 0) * dj * (Va2[j] - Ea2) / S2
    pred_d.append(float((c1 + c2).mean()))
    if len(keep):
        dk = np.clip(Ld[tgt][:, keep] + dj[:, None] * beta[None, :], 0, None) - Ld[tgt][:, keep]
        p1 = ((W1[:, keep] > 0) * dk * (Va1[keep][None, :] - Ea1[:, None])).sum(1) / S1
        p2 = ((W2[:, keep] > 0) * dk * (Va2[keep][None, :] - Ea2[:, None])).sum(1) / S2
    else:
        p1 = p2 = 0.0
    pred_p.append(float((c1 + c2 + p1 + p2).mean()))
    pred_2.append(float(-mu_t[j] * (Va1[j] + Va2[j])))
S["pred_direct"], S["pred_propagated"], S["pred_two_term"] = pred_d, pred_p, pred_2
S.to_csv(os.path.join(HERE, "decompose.csv"), index=False)

out = [f"cross-validated R2 of a linear surrogate of the projection head: {np.mean(R2):.3f} (per seed {np.round(R2, 3)})",
       f"genes compared: {len(S)}"]
for c in ["pred_direct", "pred_propagated", "pred_two_term"]:
    r = pearsonr(S[c], S["shift"]); rs = spearmanr(S[c], S["shift"])
    out.append(f"{c}: Pearson r={r[0]:.3f} (R2={r[0] ** 2:.3f}), Spearman rho={rs[0]:.3f}")
for c in ["pred_propagated"]:
    q = S.assign(d=pd.qcut(S.mean_expr.rank(method="first"), 10, labels=False))
    rr = q.groupby("d").apply(lambda x: spearmanr(x[c], x["shift"])[0], include_groups=False)
    out.append(f"{c}, Spearman within expression deciles: {np.round(rr.values, 2)}")
out.append(f"{FOCUS.capitalize()}: observed {float(S[S.gene == FOCUS]['shift'].iloc[0]):.4f}, "
           f"propagated prediction {float(S[S.gene == FOCUS].pred_propagated.iloc[0]):.4f}")
open(os.path.join(HERE, "decompose_stats.txt"), "w").write("\n".join(out)); print("\n".join(out))
