"""Ceiling of the validity metric V for a run: Spearman over the gene panel between
(native-readout prediction for REAL target cells - prediction for unsteered source cells) and the measured logFC
of the same cells (same definition as 05_evaluate.py's `real` / `model_lfc`). No steering involved.
    PYTHONPATH=src python scripts/dg_readout_ceiling.py --run pbmc_geneformer --dataset pbmc --layer 5
"""
import argparse

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

from scsteer.common import load_dataset

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--dataset", required=True)
p.add_argument("--layer", type=int, required=True)
p.add_argument("--tier", type=int, default=1)
p.add_argument("--tag", default="")
p.add_argument("--by", default=None, help="obs column: also report the ceiling within each group (e.g. cell_type)")
a = p.parse_args()
R = np.load(f"results/steer/{a.run}/L{a.layer}_token{a.tag}/steer_tier{a.tier}.npz", allow_pickle=True)
meta = pd.read_parquet(f"results/acts/{a.run}/meta.parquet")
ad = load_dataset(a.dataset)
panel = list(R["panel_genes"])
X = ad[:, panel].X[meta["adata_idx"].values].tocsr().astype(np.float32)
lib = np.asarray(ad.X[meta["adata_idx"].values].sum(1)).ravel()
X = sp.diags(1e4 / np.maximum(lib, 1)) @ X
X.data = np.log1p(X.data)
for s in ("val", "test"):
    if f"pred_{s}_tgt" not in R.files or f"pred_{s}_src" not in R.files:
        continue
    rt, rs = R[f"rows_{s}_tgt"], R[f"rows_{s}_src"]
    real = np.asarray(X[rt].mean(0)).ravel() - np.asarray(X[rs].mean(0)).ravel()
    model = R[f"pred_{s}_tgt"] - R[f"pred_{s}_src"]
    print(f"{a.run} L{a.layer}{a.tag} {s}: V ceiling = {stats.spearmanr(model, real)[0]:.3f} "
          f"(n_src {len(rs)}, n_tgt {len(rt)}, {len(panel)} genes)")
