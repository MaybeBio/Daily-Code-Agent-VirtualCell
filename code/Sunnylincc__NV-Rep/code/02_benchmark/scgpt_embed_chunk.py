import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""
Zero-shot scGPT cell embeddings (scGPT_brain checkpoint), label-free.
Mouse gene symbols are upper-cased to match the human scGPT vocabulary
(standard practice for applying scGPT to mouse data).

Usage: python scgpt_embed.py <RGC|MN> <out.npy> <seed>
scGPT keeps at most 1,200 expressed genes per cell, sampled at random (torch RNG),
so the embedding is regenerated once per evaluation seed with torch.manual_seed(seed).
"""
import sys, time, numpy as np, anndata as ad, scipy.sparse as sp, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
import torch
torch.set_num_threads(max(1, __import__("os").cpu_count()))
import json as _json
class SimpleVocab(dict):
    """Minimal stand-in for scgpt GeneVocab (torchtext-free); same token->id mapping."""
    @classmethod
    def from_file(cls, f):
        return cls(_json.load(open(f)))
    def append_token(self, t):
        if t not in self: self[t] = len(self)
    def set_default_index(self, i): self._default = i
    def __call__(self, toks): return [self.get(t, self._default) for t in toks]
    def get_stoi(self): return dict(self)
import scgpt.tasks.cell_emb as ce
ce.GeneVocab = SimpleVocab
from scgpt.tasks import embed_data

D = UPLOADS + "/NV-Rep-baseline"
MODEL = Path(UPLOADS + "/scGPT_human/scGPT_brain")
ds, out = sys.argv[1], sys.argv[2]
seed = int(sys.argv[3]); ntest = None
chunk = int(sys.argv[4]); CH = 400  # cells per chunk; RNG seeded per chunk for exact reproducibility
import random; random.seed(seed * 1000 + chunk); np.random.seed(seed * 1000 + chunk); torch.manual_seed(seed * 1000 + chunk)

if ds == "RGC":
    l = ad.read_h5ad(f"{D}/RGC_432836332235_lowinput_processed.h5ad")
    R = l.raw.X; R = R.tocsr() if sp.issparse(R) else sp.csr_matrix(R)
    R.data = np.expm1(R.data); R = sp.diags(l.obs["nCount_RNA"].values / 1e4) @ R
    R.data = np.round(R.data)
    a = ad.AnnData(sp.csr_matrix(R, dtype=np.float32), obs=l.obs[["cell_cluster"]].copy())
    a.var_names = l.raw.var_names
else:
    a = ad.read_h5ad(WORK + "/mn_sparse.h5ad")
    a.X = sp.csr_matrix(a.X, dtype=np.float32)

a.var_names = [g.upper() for g in a.var_names]
a.var_names_make_unique()
a.var["gene_name"] = a.var_names
import json
vocab = json.load(open(MODEL / "vocab.json"))
print(ds, a.shape, "genes in scGPT vocab:", int(np.isin(a.var_names, list(vocab)).sum()), flush=True)
a = a[chunk * CH:(chunk + 1) * CH].copy()
if a.n_obs == 0: sys.exit(0)

t0 = time.time()
emb = embed_data(a, MODEL, gene_col="gene_name", max_length=1200, batch_size=16,
                 device="cpu", use_fast_transformer=False, return_new_adata=False)
Z = np.asarray(emb.obsm["X_scGPT"])
print("embedding", Z.shape, f"{time.time()-t0:.0f}s", flush=True)
np.save(out, Z.astype(np.float32))
