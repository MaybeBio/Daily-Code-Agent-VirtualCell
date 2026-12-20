"""Is the susceptible-to-resilient axis already the dominant direction of the NV-Rep representation?

The axis used everywhere else is the resilient centroid minus the susceptible centroid, so it is defined
with labels taken from measured survival. Here the same representation is examined without those labels:
  PC1..PC3   principal components of the six subtype centroids, weighted equally
  cellPC1    principal component of all 575 cells
Each unsupervised direction is compared with the labelled axis by the cosine of the angle between them,
by the Spearman correlation of the cell positions, and by how well it orders the six subtypes by survival.
A null for the cosine is built from random directions in the same space.
Writes axis_unsup.csv, axis_unsup_stats.txt"""
import os, sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]; sys.path.insert(0, HERE)
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])

SURV = pd.read_csv(os.path.join(os.environ.get("NVREP_TF", os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "04_tf_analysis")), "data/processed/type_survival_estimate.csv")).set_index("type")["rel_2w"]
TYPES = sorted(set(sub))
E1 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K); E2 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K, exclude=hk)

def unit(v): return v / (np.linalg.norm(v) + 1e-12)
rows = []
for s in SEEDS:
    Z, f = train_module_fn(E1, E2, sub, all_idx, s)
    lab = unit(Z[~is_sus].mean(0) - Z[is_sus].mean(0))          # the labelled axis
    cen = np.vstack([Z[sub == t].mean(0) for t in TYPES])        # one centroid per subtype, equal weight
    cen_c = cen - cen.mean(0)
    U, S_, Vt = np.linalg.svd(cen_c, full_matrices=False)
    var = S_ ** 2 / (S_ ** 2).sum()
    Zc = Z - Z.mean(0)
    Uc, Sc, Vtc = np.linalg.svd(Zc, full_matrices=False)
    cand = {"centroid PC1": Vt[0], "centroid PC2": Vt[1], "centroid PC3": Vt[2], "cell PC1": Vtc[0]}
    rng = np.random.default_rng(s)
    null = np.abs(unit(lab) @ np.apply_along_axis(unit, 1, rng.normal(size=(2000, Z.shape[1]))).T)
    for name, v in cand.items():
        v = unit(v)
        if v @ lab < 0: v = -v
        tl = Z @ lab; tv = Z @ v
        ts = np.array([tv[sub == t].mean() for t in TYPES])
        rows.append(dict(seed=s, direction=name, cosine=float(v @ lab),
                         null_pct=float((null >= abs(v @ lab)).mean()),
                         rho_cells=float(spearmanr(tl, tv)[0]),
                         rho_type_survival=float(spearmanr(ts, SURV.loc[TYPES].values)[0]),
                         var_explained=float(var[["centroid PC1", "centroid PC2", "centroid PC3"].index(name)])
                         if name.startswith("centroid") else np.nan))
    rows.append(dict(seed=s, direction="labelled axis", cosine=1.0, null_pct=0.0, rho_cells=1.0,
                     rho_type_survival=float(spearmanr(np.array([(Z @ lab)[sub == t].mean() for t in TYPES]),
                                                       SURV.loc[TYPES].values)[0]), var_explained=np.nan))
R = pd.DataFrame(rows)
R.to_csv(os.path.join(HERE, "axis_unsup.csv"), index=False)
A = R.groupby("direction").agg(cosine=("cosine", "mean"), cosine_sd=("cosine", "std"),
                               null_pct=("null_pct", "mean"), rho_cells=("rho_cells", "mean"),
                               rho_type_survival=("rho_type_survival", "mean"),
                               var_explained=("var_explained", "mean"))
out = ["Unsupervised directions of the NV-Rep representation against the labelled axis",
       f"subtypes: {TYPES}", f"cells: {len(sub)}, models: {len(SEEDS)}", "",
       A.round(3).to_string(), "",
       "cosine            alignment with the labelled axis (1 = identical direction)",
       "null_pct          fraction of 2,000 random directions reaching that alignment",
       "rho_cells         Spearman correlation of the cell positions on the two directions",
       "rho_type_survival Spearman correlation of the six subtype means with measured two-week survival",
       "var_explained     share of the variance between the six subtype centroids"]
open(os.path.join(HERE, "axis_unsup_stats.txt"), "w").write("\n".join(out)); print("\n".join(out))
