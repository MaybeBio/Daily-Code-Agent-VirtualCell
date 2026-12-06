"""Train one method on the eight-slide spatial benchmark."""
import sys
import json
import time
from pathlib import Path

import numpy as np
import scanpy as sc
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rigorous_common import (set_seed, run_ccvae, run_scvi_default, run_scpoli,
    pca_embedding, run_harmony, run_bbknn, run_scanorama, peak_gb)

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final/spatial")
METHODS = ["Uncorrected", "Harmony", "BBKNN", "Scanorama", "scVI-default", "CC-VAE", "scPoli"]


def main(method):
    out = BASE / "runs"
    out.mkdir(exist_ok=True)
    if __import__("os").environ.get("FORCE") != "1" and (out / f"emb_{method}.npy").exists() and (out / f"runtime_{method}.json").exists():
        print(f"SKIP completed {method}", flush=True)
        return
    adata = sc.read_h5ad(BASE / "spatial_adata.h5ad")
    set_seed(0)
    start = time.time()
    graph = None
    if method == "Uncorrected":
        emb = pca_embedding(adata)
    elif method == "Harmony":
        emb = run_harmony(adata, "Batch")
    elif method == "BBKNN":
        emb, graph = run_bbknn(adata, "Batch")
    elif method == "Scanorama":
        emb = run_scanorama(adata, "Batch")
    elif method == "scVI-default":
        emb, _ = run_scvi_default(adata, "Batch")
    elif method == "CC-VAE":
        emb, _ = run_ccvae(adata, "Batch")
    elif method == "scPoli":
        emb, _ = run_scpoli(adata, "Batch")
    else:
        raise ValueError(method)
    seconds = time.time() - start
    np.save(out / f"emb_{method}.npy", emb)
    if graph is not None:
        sp.save_npz(out / "bbknn_connectivities.npz", graph["connectivities"])
    record = {"method": method, "seconds": seconds, "peak_gb": peak_gb(),
              "spots": adata.n_obs, "genes": adata.n_vars, "seed": 0}
    (out / f"runtime_{method}.json").write_text(json.dumps(record, indent=2))
    print(json.dumps(record, indent=2), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
