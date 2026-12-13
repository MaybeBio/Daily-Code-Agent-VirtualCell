"""Count thinning (Figure S3a,b, blood): does the embedding of a cell move when only its sequencing depth changes?

The same 3,000 held-out-donor cells are embedded at 100 / 50 / 25 / 10 % of their UMIs (binomial thinning, see
make_thinned_data.py). Last-layer probes are fitted on the full-depth training cells and applied unchanged to the
thinned embeddings. Per model and keep-fraction:
  true_shift   mean change of the true log total count
  pred_shift   mean change of the depth probe's prediction (0 would mean a depth-invariant embedding)
  celltype_f1  macro-F1 of the cell-type (l2) probe on the thinned cells
Writes results/thinning.csv.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import torch

from common import DEV as dev, FRACS, MODELS, fit_cls, hvg2000, load, lognorm, macro_f1, pca50, ridge

D = load()
ad, y = D.ad, D.y
tr, va = D.S["train"], D.S["val"]
cells = np.load("data/thin/cell_index.npy")
depth = torch.as_tensor(D.obs["log_ncounts"].values.astype(np.float32)[:, None], device=dev)
thin_depth = {f: sc.read_h5ad(f"data/thin/pbmc_thin_{f}.h5ad", backed="r").obs["log_ncounts"].values for f in FRACS}


def evaluate(model, layer, full, thin):
    """full: (50000, d) full-depth embeddings; thin: dict frac -> (3000, d)."""
    F = torch.as_tensor(np.asarray(full, dtype=np.float32), device=dev)
    mu, sd = F[tr].mean(0), F[tr].std(0) + 1e-6
    z = lambda a: (torch.as_tensor(np.asarray(a, dtype=np.float32), device=dev) - mu) / sd
    Z = (F - mu) / sd
    W, b, _, _ = fit_cls(Z, y, D.n_cls, tr, va)
    w, wmu, _ = ridge(Z, depth, tr, va)
    w, wmu = w[:, 0], wmu[0]
    d100 = z(thin["100"]) @ w + wmu
    rows = []
    for f in FRACS:
        Zf = z(thin[f])
        rows.append(dict(model=model, layer=layer, frac=int(f) / 100,
                         true_shift=float((thin_depth[f] - thin_depth["100"]).mean()),
                         pred_shift=((Zf @ w + wmu) - d100).mean().item(),
                         celltype_f1=macro_f1(y[cells], (Zf @ W + b).argmax(1))))
    return rows


rows = []
for m in MODELS:
    full = np.load(f"emb/{m}_mean.npy", mmap_mode="r")
    thin = {f: np.load(f"emb_thin/{m}_thin{f}_mean.npy", mmap_mode="r") for f in FRACS}
    L = full.shape[1] - 1  # last layer
    rows += evaluate(m, L, full[:, L], {f: thin[f][:, L] for f in FRACS})
    print("done", m, flush=True)
# reference: PCA-50 of library-size-normalised log counts (HVGs and PCA fitted on training cells, as in make_baselines.py)
hvg = hvg2000(ad, tr)
H = lognorm(ad, hvg)
proj = pca50(H, tr)
rows += evaluate("pca50", -1, proj(H), {f: proj(lognorm(sc.read_h5ad(f"data/thin/pbmc_thin_{f}.h5ad"), hvg)) for f in FRACS})

df = pd.DataFrame(rows)
df.to_csv("results/thinning.csv", index=False)
pd.set_option("display.width", 200)
print(df.round(3).to_string(index=False))
