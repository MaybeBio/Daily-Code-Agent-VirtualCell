"""Step 3: Geneformer V1-10M zero-shot embeddings for the combined subsample (resumable).

Usage: python -m src.s3_embed [max_len=512] [limit_cells=0]
"""
import pickle
import sys
import time

import anndata as ad
import numpy as np

from .common import H5AD, OUT
from .gf import GF

CHUNK = 4000


def main(max_len: int = 512, limit: int = 0) -> None:
    a = ad.read_h5ad(H5AD / "combined.h5ad")
    if limit:
        a = a[:limit].copy()
    g = GF(max_len=max_len)
    counts = a.layers["counts"]
    tot = np.asarray(counts.sum(1)).ravel()
    t0 = time.time()
    seqs, cols = g.tokenize(counts, a.var_names, tot)
    print(f"tokenised {a.n_obs} cells in {time.time()-t0:.0f}s", flush=True)
    with open(OUT / f"gf_tokens_L{max_len}.pkl", "wb") as f:
        pickle.dump({"obs_names": list(a.obs_names), "seqs": seqs, "cols": cols, "var_names": list(a.var_names)}, f)

    emb_path = OUT / f"gf_emb_L{max_len}.npy"
    done = OUT / f"gf_emb_L{max_len}.partial.npz"
    emb = np.zeros((a.n_obs, g.model.config.hidden_size), dtype=np.float32)
    start = 0
    if done.exists():
        z = np.load(done)
        start = int(z["n"])
        emb[:start] = z["emb"][:start]
        print("resuming from", start, flush=True)
    for s in range(start, a.n_obs, CHUNK):
        e = min(a.n_obs, s + CHUNK)
        emb[s:e] = g.embed(seqs[s:e], batch_size=32)
        np.savez(done, emb=emb, n=e)
        rate = (e - start) / (time.time() - t0)
        print(f"{e}/{a.n_obs} cells  ({rate:.1f} cells/s overall)", flush=True)
    np.save(emb_path, emb)
    print("saved", emb_path, emb.shape)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 512, int(sys.argv[2]) if len(sys.argv) > 2 else 0)
