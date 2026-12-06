"""Depth-thinning experiment: does the embedding of a cell move when only its sequencing depth changes?

The same 3000 held-out-donor cells are embedded at 100 / 50 / 25 / 10 % of their UMIs
(binomial thinning, see make_thinned_data.py). Probes are trained on the ordinary
full-depth training split and applied unchanged to the thinned embeddings.

Per model x layer x keep-fraction we report
  pred_shift     mean change of the depth probe's prediction of log(library size)
                 (true change is log f; 0 would mean a depth-invariant embedding)
  celltype_f1    macro-F1 of the cell-type (l2) probe on thinned cells
  celltype_agree fraction of cells whose predicted type is the same as at full depth
  move_ratio     mean displacement from the full-depth embedding, in units of the mean
                 distance between two random cells (standardised feature space)
  along_depth    share of the squared displacement lying on the depth-probe direction

Writes results/thinning.csv.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import torch

from common import DEV as dev, FRACS, MODELS, fit_cls, hvg2000, load, lognorm, macro_f1, pca50, ridge

LAYER_FRACS = [0.0, 1 / 3, 2 / 3, 1.0]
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
    wdir = w / w.norm()
    perm = torch.randperm(len(tr), generator=torch.Generator().manual_seed(0))[:3000].to(dev)
    scale = (Z[tr][perm] - Z[tr][perm.roll(1)]).norm(dim=1).mean().item()
    Z100 = z(thin["100"])
    pred100 = (Z100 @ W + b).argmax(1)
    d100 = Z100 @ w + wmu
    yt = y[cells]
    rows = []
    for f in FRACS:
        Zf = z(thin[f])
        pred = (Zf @ W + b).argmax(1)
        disp = Zf - Z100
        rows.append(dict(
            model=model, layer=layer, frac=int(f) / 100,
            true_shift=float((thin_depth[f] - thin_depth["100"]).mean()),
            pred_shift=((Zf @ w + wmu) - d100).mean().item(),
            celltype_f1=macro_f1(yt, pred),
            celltype_agree=(pred == pred100).float().mean().item(),
            move_ratio=disp.norm(dim=1).mean().item() / scale,
            along_depth=((disp @ wdir) ** 2).sum().item() / max((disp ** 2).sum().item(), 1e-12),
        ))
    return rows


rows = []
for m in MODELS:
    full = np.load(f"emb/{m}_mean.npy", mmap_mode="r")
    thin = {f: np.load(f"emb_thin/{m}_thin{f}_mean.npy", mmap_mode="r") for f in FRACS}
    L = full.shape[1] - 1
    for l in sorted({round(L * a) for a in LAYER_FRACS}):
        rows += evaluate(m, l, full[:, l], {f: thin[f][:, l] for f in FRACS})
        print("done", m, l, flush=True)
# reference: PCA-50 of library-size-normalised log counts (HVGs and PCA fitted on training cells, as in make_baselines.py)
hvg = hvg2000(ad, tr)
H = lognorm(ad, hvg)
proj = pca50(H, tr)
rows += evaluate("pca50", -1, proj(H), {f: proj(lognorm(sc.read_h5ad(f"data/thin/pbmc_thin_{f}.h5ad"), hvg)) for f in FRACS})

df = pd.DataFrame(rows)
df.to_csv("results/thinning.csv", index=False)
pd.set_option("display.width", 200)
print(df.round(3).to_string(index=False))
