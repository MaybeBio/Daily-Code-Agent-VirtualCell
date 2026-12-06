"""Real-data latent-dimension sensitivity and true model-retraining stability."""
import sys
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rigorous_common import run_ccvae, evaluate_embedding, leiden_labels
from prepare_real import stratified_sample

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final")
OUT = BASE / "stability"
OUT.mkdir(exist_ok=True)
DIMS = [5, 10, 20, 30, 50]


def main():
    adata = sc.read_h5ad(BASE / "real50k/validation/validation_50k.h5ad")
    ids = stratified_sample(adata.obs, 30000, 0)
    adata = adata[ids].copy()
    meta = adata.obs.copy()
    rows, clusters = [], {}
    for dim in DIMS:
        seeds = [0, 1, 2] if dim == 20 else [0]
        for seed in seeds:
            start = time.time()
            emb, model = run_ccvae(adata.copy(), "Batch", epochs=50,
                                   n_latent=dim, seed=seed)
            result, _ = evaluate_embedding(emb, meta, "validation_30k", "CC-VAE")
            result.update({"n_latent": dim, "seed": seed, "seconds": time.time() - start})
            labels = leiden_labels(emb, resolution=1.0, k=25, seed=seed)
            clusters[(dim, seed)] = labels
            rows.append(result)
            np.save(OUT / f"emb_dim{dim}_seed{seed}.npy", emb)
            pd.DataFrame(rows).to_csv(OUT / "latentdim_real.csv", index=False)
            print(json.dumps(result, indent=2), flush=True)
            del model, emb

    stability = []
    for left in [0, 1, 2]:
        for right in range(left + 1, 3):
            a, b = clusters[(20, left)], clusters[(20, right)]
            stability.append({"n_latent": 20, "seed_left": left, "seed_right": right,
                              "ARI_between_retrained_models": adjusted_rand_score(a, b),
                              "NMI_between_retrained_models": normalized_mutual_info_score(a, b),
                              "n_clusters_left": len(set(a)), "n_clusters_right": len(set(b))})
    pd.DataFrame(stability).to_csv(OUT / "retrained_seed_stability.csv", index=False)
    print("REAL STABILITY DONE", flush=True)


if __name__ == "__main__":
    main()
