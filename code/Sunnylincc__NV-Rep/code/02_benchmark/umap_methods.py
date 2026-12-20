import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""UMAP of the test cells (seed 42 split) in each method's representation, for the ATACompass-style UMAP grid.
NV-Rep's module is trained on the training cells only, so test cells were never seen with labels.
NV-Rep uses the K chosen by nested cross-validation (nested_metrics_{ds}.csv). ONLY_NVREP=1 recomputes only the NV-Rep rows.
Usage: python umap_methods.py <MN|RGC>   writes umap_{ds}.csv (x, y per cell and method, true and predicted label)"""
import sys, os
ds = sys.argv[1]; sys.argv = ["x", ds, "42"]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fm_plus_nvrep.py")).read().split("\nseed = (")[0])
import umap
W = os.path.dirname(os.path.abspath(__file__)); seed = 42
task = "subtype" if ds == "RGC" else "4class"; y = lab[task]
tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=seed)
NK = pd.read_csv(f"{W}/nested_metrics_{ds}.csv")   # K chosen by nested cross-validation for this split (nested_k.py)
K = int(NK[(NK.task == task) & (NK.seed == seed) & (NK.variant == "+ NV-Rep")].K_selected.iloc[0]); print("NV-Rep K =", K)
E1, E2 = topk_embed(L, genes, k=K), topk_embed(L, genes, k=K, exclude=HK)
Z = {"NV-Rep": nvrep_module(E1, E2, y, tr, seed)}
OLD = f"{W}/umap_{ds}.csv"
if os.environ.get("ONLY_NVREP") and os.path.exists(OLD): KEEP = pd.read_csv(OLD); KEEP = KEEP[KEEP.method != "NV-Rep"]
else:
    KEEP = None; Z.update({"scVI": scvi_latent(HVG, seed), "scGPT": np.load(f"{W}/scgpt_{ds}_seed{seed}.npy"), "scFoundation": np.load(f"{W}/scfoundation_{ds}.npy"),
                           "GenePT": genept_w(L, genes)})
rows = []
for m, z in Z.items():
    p, _, _ = knn(z, y, tr, te)
    u = umap.UMAP(n_neighbors=15, min_dist=.3, metric="cosine", random_state=0).fit_transform(z[te])
    rows += [dict(method=m, cell=int(i), x=a, y=b, true=t, pred=q) for i, (a, b), t, q in zip(te, u, y[te], p)]
    print(m, round(float((p == y[te]).mean()), 3), flush=True)
pd.concat([KEEP, pd.DataFrame(rows)] if KEEP is not None else [pd.DataFrame(rows)]).to_csv(OLD, index=False)
