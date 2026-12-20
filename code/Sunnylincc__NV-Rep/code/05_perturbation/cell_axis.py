"""Project every RGC of the NV-Rep atlas onto the susceptible-to-resilient axis and order cells along it.
The axis of each of the five models is the resilient centroid minus the susceptible centroid; each cell's
position is the projection onto that axis, min-max scaled within a model and averaged over models.
Writes cell_axis.csv with the ordering, subtype, gene programs and selected genes."""
import os, sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]; sys.path.insert(0, HERE)
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])

E1 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K); E2 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K, exclude=hk)
pos = []
for s in SEEDS:
    Z, f = train_module_fn(E1, E2, sub, all_idx, s)
    ax = Z[~is_sus].mean(0) - Z[is_sus].mean(0)
    t = (Z @ ax) / (ax @ ax)
    pos.append((t - t.min()) / (t.max() - t.min()))
P = np.mean(pos, 0)

D = pd.read_csv(os.path.join(HERE, "atlas_genes.csv"), index_col=0)
gi_ = {g: i for i, g in enumerate(genes)}
def prog(gs):
    c = np.array([gi_[g] for g in gs if g in gi_])
    v = Ld[:, c]; z = (v - v.mean(0)) / (v.std(0) + 1e-9)
    return z.mean(1)
out = pd.DataFrame(dict(cell=np.arange(len(P)), axis_pos=P, subtype=sub,
                        susceptible=is_sus.astype(int),
                        vulnerability=prog(D.index[D["class"] == "vulnerability driver"]),
                        resilience=prog(D.index[D["class"] == "resilience driver"])))
for g in [g.upper() for g in CFG["candidates"]]:
    if g in gi_: out[g] = Ld[:, gi_[g]]
ordr = np.argsort(P)
out = out.iloc[ordr].reset_index(drop=True)
out.to_csv(os.path.join(HERE, "cell_axis.csv"), index=False)
# genes whose expression varies most along the axis, among genes detected in at least 20% of cells
det = (Ld > 0).mean(0); cand = np.where(det >= 0.2)[0]
V = Ld[:, cand]; Vz = (V - V.mean(0)) / (V.std(0) + 1e-9)
rk = pd.Series(P).rank().values; rk = (rk - rk.mean()) / rk.std()
r = (Vz * rk[:, None]).mean(0)
R = pd.Series(r, index=genes[cand]).sort_values()
keep = list(R.index[:15]) + list(R.index[-15:])
pd.DataFrame(Ld[np.ix_(ordr, [gi_[g] for g in keep])], columns=keep).to_csv(
    os.path.join(HERE, "cell_axis_genes.csv"), index=False)
R.to_csv(os.path.join(HERE, "cell_axis_gene_r.csv"))
L_ = [f"cells {len(out)}", f"axis vs vulnerability program {spearmanr(out.axis_pos, out.vulnerability)}",
      f"axis vs resilience program {spearmanr(out.axis_pos, out.resilience)}",
      f"axis vs {FOCUS.capitalize()} {spearmanr(out.axis_pos, out[FOCUS])}"]
for t in sorted(set(sub)):
    m = out.subtype == t
    r = spearmanr(out.axis_pos[m], out.vulnerability[m])[0]
    L_.append(f"within {t}: n={m.sum()} axis range {out.axis_pos[m].min():.2f}-{out.axis_pos[m].max():.2f} "
              f"rho(axis, vulnerability)={r:.2f}")
open(os.path.join(HERE, "cell_axis_stats.txt"), "w").write("\n".join(map(str, L_))); print("\n".join(map(str, L_)))
