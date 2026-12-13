"""Label-free depth correction (Supplementary E, blood): project out the directions along which last-layer embeddings
move when cells are thinned.

The directions are estimated without labels from 3,000 training-donor cells embedded at full, 25 % and 10 % depth: the
top-k right singular vectors of the stacked displacements. The projection is applied to all embeddings, the probes are
refitted on the projected training embeddings, and they are scored on the 3,000 held-out-donor cells thinned to 10 %
(f1_010, with a 95 % interval of the gain over k = 0 from 200 paired bootstrap resamples of these cells) and on all
held-out-donor cells at full depth (full_test_*). Writes results/thin_projection.csv.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import torch

from common import DEV as dev, MODELS, fit_cls, hvg2000, load, lognorm, macro_f1 as mf1, pca50, pearson_cols, ridge

KS = [0, 1, 5, 10, 20, 50]
EVAL = ["010"]  # thinned held-out cells that are scored
D = load()
ad, S, y = D.ad, D.S, D.y
cells = np.load("data/thin/cell_index.npy")
P = torch.as_tensor(D.Pr, device=dev)
BOOT = np.random.default_rng(0).integers(0, len(cells), (200, len(cells)))


def run(model, full, thin, thin_tr):
    F = torch.as_tensor(np.asarray(full, dtype=np.float32), device=dev)
    mu, sd = F[S["train"]].mean(0), F[S["train"]].std(0)
    keep = sd > 1e-8
    z = lambda a: ((torch.as_tensor(np.asarray(a, dtype=np.float32), device=dev) - mu) / (sd + 1e-6))[:, keep]
    Z, Zt, Ztr = z(full), {f: z(v) for f, v in thin.items()}, {f: z(v) for f, v in thin_tr.items()}
    disp = torch.cat([Ztr[f] - Ztr["100"] for f in ["025", "010"]])
    Vt = torch.linalg.svd(disp, full_matrices=False)[2]
    yc, te = y[cells], S["test_ood"]
    rows, base = [], {}
    for k in KS:
        if k >= Z.shape[1]:
            continue
        M = torch.eye(Z.shape[1], device=dev) - Vt[:k].T @ Vt[:k]
        Zk = Z @ M
        W, b, _, _ = fit_cls(Zk, y, D.n_cls, S["train"], S["val"])
        Wp, pmu, _ = ridge(Zk, P, S["train"], S["val"])
        r = dict(model=model, k=k, full_test_f1=mf1(y[te], (Zk[te] @ W + b).argmax(1)),
                 full_test_protein_resid_r=pearson_cols(Zk[te] @ Wp + pmu, P[te]).mean().item())
        for f in EVAL:
            pred = ((Zt[f] @ M) @ W + b).argmax(1).cpu().numpy()
            bs = np.array([mf1(yc[i], pred[i]) for i in BOOT])
            if k == 0:
                base[f] = bs
            d = bs - base[f]
            r[f"f1_{f}"] = mf1(yc, pred)
            r[f"gain_{f}_lo"], r[f"gain_{f}_hi"] = np.percentile(d, 2.5), np.percentile(d, 97.5)
        rows.append(r)
    print("done", model, flush=True)
    return rows


FR = ["100", "025", "010"]  # thinned training-donor cells that define the directions
rows = []
for m in MODELS:
    E = np.load(f"emb/{m}_mean.npy", mmap_mode="r")
    ld = lambda d, f: np.load(f"{d}/{m}_thin{f}_mean.npy", mmap_mode="r")[:, -1]
    rows += run(m, E[:, -1], {f: ld("emb_thin", f) for f in EVAL}, {f: ld("emb_thin_train", f) for f in FR})
hvg = hvg2000(ad, S["train"])
H = lognorm(ad, hvg)
pc50 = pca50(H, S["train"])
proj = lambda path: pc50(lognorm(sc.read_h5ad(path), hvg))
rows += run("pca50", pc50(H), {f: proj(f"data/thin/pbmc_thin_{f}.h5ad") for f in EVAL},
            {f: proj(f"data/thin_train/pbmc_thintrain_{f}.h5ad") for f in FR})
df = pd.DataFrame(rows)
df.to_csv("results/thin_projection.csv", index=False)
pd.set_option("display.width", 300); print(df.round(3).to_string(index=False))
