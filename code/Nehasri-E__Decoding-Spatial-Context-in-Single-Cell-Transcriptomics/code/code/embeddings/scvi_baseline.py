"""scVI baseline for any dataset: raw counts, all panel genes, 30-d latent, one model over all sections,
no batch key (same recipe as MERFISH), so scVI sees expression only."""
import argparse, numpy as np, anndata as ad
from pathlib import Path
ap = argparse.ArgumentParser(); ap.add_argument("--h5ad", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--name", required=True); ap.add_argument("--epochs", type=int, default=200)
args = ap.parse_args()
import scvi
scvi.settings.seed = 0
a = ad.read_h5ad(args.h5ad)
if "counts" in a.layers: a.X = a.layers["counts"].copy()
a = ad.AnnData(a.X, obs=a.obs[[]].copy(), var=a.var[[]].copy())
scvi.model.SCVI.setup_anndata(a)
m = scvi.model.SCVI(a, n_latent=30)
m.train(max_epochs=args.epochs, early_stopping=True, enable_progress_bar=False, batch_size=1024)
Z = m.get_latent_representation()
out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
np.save(out / f"scVI_{args.name}.npy", Z.astype(np.float32)); np.save(out / f"scVI_{args.name}_obs.npy", np.asarray(a.obs_names).astype(str))
print("saved", Z.shape)
