"""Non-foundation-model baselines: log-normalised HVGs (HVG-2000), their first 50 PCs (PCA-50) and an scVI latent.

Everything is fitted on the training cells only (blood: donors P1-P6; bone marrow: sites 1-3) and then applied to all
cells, so the held-out donors and site are as unseen for the baselines as for the probes.
Saves emb/base_<name>.npy with shape (cells, dim).
"""
import argparse

import numpy as np
import scanpy as sc
import scvi
import torch

from common import hvg2000, lognorm, pca50

p = argparse.ArgumentParser()
p.add_argument("--data", default="data/pbmc50k.h5ad")
p.add_argument("--outdir", default="emb")
args = p.parse_args()
ad = sc.read_h5ad(args.data)
train = (ad.obs["split"] == "train").values

hvg = hvg2000(ad, train)
H = lognorm(ad, hvg)  # normalised by the total count over all genes
np.save(f"{args.outdir}/base_hvg2000.npy", H.astype(np.float16))
np.save(f"{args.outdir}/base_pca50.npy", pca50(H, train)(H).astype(np.float16))

# scVI without a batch covariate (an unsupervised embedding of the same genes, raw counts)
scvi.settings.seed = 0
full = ad[:, hvg].copy()
full.layers["counts"] = full.X.copy()
tr_ad = full[train].copy()
scvi.model.SCVI.setup_anndata(tr_ad, layer="counts")
model = scvi.model.SCVI(tr_ad, n_latent=30, n_layers=2, gene_likelihood="nb")
model.train(max_epochs=100, early_stopping=True, accelerator="gpu" if torch.cuda.is_available() else "cpu",
            enable_progress_bar=False)
lat = model.get_latent_representation(full)
np.save(f"{args.outdir}/base_scvi30.npy", lat.astype(np.float16))
print("scVI latent:", lat.shape)
