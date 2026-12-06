"""Can the sequencing-depth signal be removed linearly, and what does removing it cost (Figure S3c, blood)?

For the last layer of each model (mean pooling) and for PCA-50, the standardised embedding is edited by
  none        no edit
  probe_dir   projecting out the single direction of the ridge probe for log total RNA count
  leace       least-squares concept erasure of (log total RNA count, log genes detected): the smallest edit after
              which no linear probe can predict either quantity on the training cells (Belrose et al. 2023)
and PCA-50 is also given the two depth covariates as extra features (pca50_plus_depth). All probes are refitted on the
edited training embeddings and scored on held-out donors: depth_r2, celltype_f1, protein_resid_r.
Writes results/erasure.csv.
"""
import numpy as np
import pandas as pd
import torch

from common import DEV, MODELS, fit_cls, hvg2000, load, lognorm, macro_f1, pca50, pearson_cols, ridge, standardise

D = load()
ad, S, y = D.ad, D.S, D.y
tr, va, te = S["train"], S["val"], S["test_ood"]
Zc = np.stack([D.obs["log_ncounts"].values, D.obs["log_ngenes"].values], 1).astype(np.float32)
P_res = torch.as_tensor(D.Pr, device=DEV)
depth = torch.as_tensor(Zc[:, :1], device=DEV)


def evaluate(model, edit, Z):
    W, b, _, _ = fit_cls(Z, y, D.n_cls, tr, va)
    out = dict(model=model, edit=edit)
    wd, dmu, _ = ridge(Z, depth, tr, va)
    pd_ = Z[te] @ wd + dmu
    out["depth_r2"] = (1 - ((pd_ - depth[te]) ** 2).sum() / ((depth[te] - depth[te].mean()) ** 2).sum()).item()
    with torch.no_grad():
        out["celltype_f1"] = macro_f1(y[te], (Z[te] @ W + b).argmax(1))
    wp, pmu, _ = ridge(Z, P_res, tr, va)
    out["protein_resid_r"] = pearson_cols(Z[te] @ wp + pmu, P_res[te]).mean().item()
    return out


def run(model, full):
    Z = standardise(full, tr)
    d = Z.shape[1]
    I = torch.eye(d, device=DEV)
    rows = [evaluate(model, "none", Z)]
    w, _, _ = ridge(Z, depth, tr, va)
    u = (w / w.norm()).reshape(-1, 1)
    rows.append(evaluate(model, "probe_dir", Z @ (I - u @ u.T)))
    # LEACE: whiten, project out the column space of the whitened cross-covariance with the concepts, unwhiten
    Xtr = Z[tr].double()
    C = torch.as_tensor(Zc[tr], device=DEV).double()
    C = C - C.mean(0)
    ev, V = torch.linalg.eigh(Xtr.T @ Xtr / len(Xtr))
    ev = ev.clamp(min=ev.max() * 1e-8)
    Wh, Wh_inv = (V / ev.sqrt()) @ V.T, (V * ev.sqrt()) @ V.T
    Q, _ = torch.linalg.qr(Wh @ (Xtr.T @ C / len(Xtr)))
    rows.append(evaluate(model, "leace", Z @ (torch.eye(d, device=DEV, dtype=torch.float64) - Wh @ Q @ Q.T @ Wh_inv).float()))
    print("done", model, flush=True)
    return rows


rows = []
for m in MODELS:
    rows += run(m, np.load(f"emb/{m}_mean.npy", mmap_mode="r")[:, -1])
H = lognorm(ad, hvg2000(ad, tr))
pc = pca50(H, tr)(H)
rows += run("pca50", pc)
# converse test: give PCA-50 the two depth covariates that the foundation models encode
rows.append(evaluate("pca50_plus_depth", "none", standardise(np.hstack([pc, Zc]), tr)))
df = pd.DataFrame(rows)
df.to_csv("results/erasure.csv", index=False)
pd.set_option("display.width", 250); print(df.round(3).to_string(index=False))
