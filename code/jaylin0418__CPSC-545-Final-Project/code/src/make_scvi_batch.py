"""scVI with the donor as batch covariate: a batch-corrected counterpart of the scVI baseline in make_baselines.py.

The baseline scVI in make_baselines.py has no batch covariate, so, like PCA, its latent keeps donor information.
This script trains the same model (same 2,000 HVGs, 30 latent dimensions, 2 layers, NB likelihood, training cells only)
with batch_key = donor, so the decoder explains donor differences and the latent is pushed to drop them.

Held-out donors are not batches of the trained model. With scvi-tools' default encode_covariates=False the encoder does
not read the batch label, so their latent does not depend on which label they carry; we give them a training donor's
label and check that a different label gives the same latent.

Saves <outdir>/base_scvi30_donor.npy.
"""
import argparse

import numpy as np
import scanpy as sc
import scvi
import torch

from common import hvg2000

p = argparse.ArgumentParser()
p.add_argument("--data", default="data/pbmc50k.h5ad")
p.add_argument("--outdir", default="emb")
args = p.parse_args()
ad = sc.read_h5ad(args.data)
train = (ad.obs["split"] == "train").values

full = ad[:, hvg2000(ad, train)].copy()  # the same HVGs as make_baselines.py
full.layers["counts"] = full.X.copy()
full.obs["batch"] = full.obs["donor"].astype(str)

scvi.settings.seed = 0
tr_ad = full[train].copy()
scvi.model.SCVI.setup_anndata(tr_ad, layer="counts", batch_key="batch")
model = scvi.model.SCVI(tr_ad, n_latent=30, n_layers=2, gene_likelihood="nb")
assert not model.module.encode_covariates
model.train(max_epochs=100, early_stopping=True, accelerator="gpu" if torch.cuda.is_available() else "cpu",
            enable_progress_bar=False)
train_donors = sorted(set(tr_ad.obs["batch"]))
print("batches in the model:", train_donors)


def latent(placeholder):
    q = full.copy()
    unseen = ~q.obs["batch"].isin(train_donors)
    q.obs.loc[unseen, "batch"] = placeholder
    return model.get_latent_representation(q), int(unseen.sum())


lat, n_unseen = latent(train_donors[0])
lat2, _ = latent(train_donors[-1])
print(f"cells of held-out donors: {n_unseen}; max |latent difference| between two placeholder labels: "
      f"{np.abs(lat - lat2).max():.2e}")
assert np.allclose(lat, lat2, atol=1e-4)
np.save(f"{args.outdir}/base_scvi30_donor.npy", lat.astype(np.float16))
print("saved", lat.shape)
