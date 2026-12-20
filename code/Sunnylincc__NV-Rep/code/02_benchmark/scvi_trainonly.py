import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""scVI baseline refitted on training cells only (inductive protocol).

In fm_plus_nvrep.py, the HVGs, the housekeeping-like genes and the scVI model were fitted once per seed on ALL cells,
including the test cells and, in the held-out-subtype task, the held-out subtype. Here, for every split:
  1. HVGs (top 2,000 by variance of log-normalized expression) and housekeeping-like genes (detected in >= 90% of
     cells) are computed on the training cells only;
  2. scVI is trained on the training cells only (same architecture and training settings as before);
  3. test cells are mapped into the trained model with get_latent_representation (no training on them).
For the held-out-subtype task, training cells are the five remaining subtypes, so the held-out subtype is never
seen by scVI. Everything else (splits, seeds, KNN k = 10 cosine, NV-Rep module, metrics) is imported unchanged
from fm_plus_nvrep.py.

Usage: python scvi_trainonly.py <MN|RGC> <seed|LOSO_seed> [--transductive]
--transductive reproduces the original all-cells protocol, used only to check that this environment reproduces
the published numbers. Output: scvi_trainonly/{ds}_{arg}.csv (or scvi_transductive/...)."""
import sys, os
ds, arg = sys.argv[1], sys.argv[2]; TRANSDUCTIVE = "--transductive" in sys.argv
_argv = sys.argv; sys.argv = ["x", ds, "42"]
exec(open(os.path.join(WORK, "fm_plus_nvrep.py")).read().split("\nseed = (")[0])   # shared code, no scVI is run here
sys.argv = _argv; ds, arg = sys.argv[1], sys.argv[2]   # the shared block overwrites ds/arg, restore them

def gene_sets(cells):
    """HVG and HVG without housekeeping-like genes, computed on the given cells only."""
    Lc = L[cells]; Xc = X[cells]
    hk = np.asarray((Xc > 0).mean(0)).ravel() >= 0.9
    v = np.asarray(Lc.power(2).mean(0) - np.square(Lc.mean(0))).ravel()
    hvg = np.argsort(-v)[:2000]
    return hvg, np.array([g for g in hvg if not hk[g]])

def scvi_fit_map(gidx, tr, seed):
    """Train scVI on training cells (columns gidx) and return latent coordinates of ALL cells."""
    c = X[:, gidx].copy(); c.data = np.round(np.clip(c.data, 0, None)); c = sp.csr_matrix(c)
    scvi.settings.seed = seed
    btr = ad.AnnData(c[tr]); scvi.model.SCVI.setup_anndata(btr)
    vi = scvi.model.SCVI(btr, n_hidden=128, n_latent=128, n_layers=1, dropout_rate=0.1, gene_likelihood="zinb")
    vi.train(max_epochs=400, early_stopping=True, early_stopping_patience=20, accelerator="cpu", enable_progress_bar=False)
    ball = ad.AnnData(c); scvi.model.SCVI.setup_anndata(ball)
    return vi.get_latent_representation(adata=ball)

def scvi_pair(tr, seed):
    if TRANSDUCTIVE:   # original protocol: genes and model fitted on all cells
        allc = np.arange(n); h1, h2 = HVG, HVG_noHK; tr = allc
    else:
        h1, h2 = gene_sets(tr)
    return scvi_fit_map(h1, tr, seed), scvi_fit_map(h2, tr, seed)

seed = int(arg.split("_")[1]) if arg.startswith("LOSO") else int(arg)
rows = []
if TRANSDUCTIVE: CACHE = scvi_pair(None, seed)   # one model per seed, shared by tasks and folds, as before
def reps(tr):
    A, B = CACHE if TRANSDUCTIVE else scvi_pair(tr, seed)
    return [("alone", A), ("+ NV-Rep", nvrep_module(A, B, y, tr, seed))]

if arg.startswith("LOSO"):
    y = lab["susceptibility"]; pool = {}
    for held in sorted(np.unique(sub)):
        te = np.where(sub == held)[0]; tr = np.where(sub != held)[0]
        for variant, Z in reps(tr):
            p, P, cls = knn(Z, y, tr, te)
            rows.append(dict(dataset=ds, task="susceptibility_LOSO_split", base="scVI", variant=variant, split=held, true_label=y[te][0], seed=seed,
                             Accuracy=accuracy_score(y[te], p), n_test=len(te)))
            pool.setdefault(variant, []).append((y[te], p, P[:, list(cls).index("Susceptible")]))
        print(held, "done", flush=True)
    for variant, L_ in pool.items():
        yt = np.concatenate([a for a, _, _ in L_]); p = np.concatenate([b for _, b, _ in L_]); ps = np.concatenate([c for _, _, c in L_])
        pos = (yt == "Susceptible").astype(int)
        rows.append(dict(dataset=ds, task="susceptibility_LOSO", base="scVI", variant=variant, seed=seed, **met(yt, p),
                         AUROC=roc_auc_score(pos, ps), AUPRC=average_precision_score(pos, ps)))
else:
    for task, y in lab.items():
        if task == "susceptibility": continue
        tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=seed)
        for variant, Z in reps(tr):
            p, P, cls = knn(Z, y, tr, te)
            rows.append(dict(dataset=ds, task=task, base="scVI", variant=variant, seed=seed, **met(y[te], p), **auc_metrics(y[te], P, cls)))
        print(task, "done", flush=True)
OD = os.path.join(WORK, "scvi_transductive" if TRANSDUCTIVE else "scvi_trainonly"); os.makedirs(OD, exist_ok=True)
R = pd.DataFrame(rows); R.to_csv(f"{OD}/{ds}_{arg}.csv", index=False)
print(R[~R.task.str.endswith("_split")].groupby(["task", "variant"])[["Accuracy", "AUROC"]].mean().round(3), flush=True)
