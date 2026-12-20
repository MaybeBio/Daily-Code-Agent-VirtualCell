import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""UMAP of test cells (seed 42 split) for each base model alone and with the NV-Rep module, for the Fig. 3 UMAP grid.
Base models and module exactly as in fm_plus_nvrep.py (scVI second view = scVI on variable genes without housekeeping genes;
GenePT second view = GenePT without housekeeping genes; scGPT and scFoundation, dropout view). NV-Rep column, stage 1 alone and
full NV-Rep at the K chosen by nested cross-validation for this split. Module trained on training cells only.
Usage: python umap_plus.py <MN|RGC>   writes umap_plus_{ds}.csv (method, variant, cell, x, y, true, pred)"""
import sys, os
ds = sys.argv[1]; sys.argv = ["x", ds, "42"]
W = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(W, "fm_plus_nvrep.py")).read().split("\nseed = (")[0])
import umap
seed = 42; task = "subtype" if ds == "RGC" else "4class"; y = lab[task]
tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=seed)
NK = pd.read_csv(f"{W}/nested_metrics_{ds}.csv")
K = int(NK[(NK.task == task) & (NK.seed == seed) & (NK.variant == "+ NV-Rep")].K_selected.iloc[0]); print("NV-Rep K =", K, flush=True)
B = [("GenePT", genept_w(L, genes), genept_w(L, genes, panel=~HK), False),
     ("scGPT", np.load(f"{W}/scgpt_{ds}_seed{seed}.npy"), None, True),
     ("scFoundation", np.load(f"{W}/scfoundation_{ds}.npy"), None, True),
     ("scVI", scvi_latent(HVG, seed), scvi_latent(HVG_noHK, seed), False),
     ("NV-Rep", topk_embed(L, genes, k=K), topk_embed(L, genes, k=K, exclude=HK), False)]
rows = []
for m, A, V, dv in B:
    for variant, Z in [("alone", A), ("+ NV-Rep module", nvrep_module(A, A if V is None else V, y, tr, seed, dropout_view=dv))]:
        p, _, _ = knn(Z, y, tr, te)
        u = umap.UMAP(n_neighbors=15, min_dist=.3, metric="cosine", random_state=0).fit_transform(Z[te])
        rows += [dict(method=m, variant=variant, cell=int(i), x=a, y=b, true=t, pred=q) for i, (a, b), t, q in zip(te, u, y[te], p)]
        print(m, variant, round(float((p == y[te]).mean()), 3), flush=True)
pd.DataFrame(rows).to_csv(f"{W}/umap_plus_{ds}.csv", index=False)
