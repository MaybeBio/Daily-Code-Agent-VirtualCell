"""Multiome aim, independent check of the GPU feature-encoding path of 07_multiome_extract.py (small GPU job).
In 07_multiome_extract.py the in-loop check compares GpuEnc with Dictionary.encode of the SAME Dictionary object, whose
SAE module has been moved to the GPU -- for SAEs that comparison shares the module. Here the reference is a second,
freshly loaded Dictionary kept on the CPU, applied to stored Cano-Gamez token activations (results/acts/<run>/tok_L<l>.npy).
Also reports the vocabulary coverage of the Katko var_names for scGPT (the other models record it in extract_meta.json).
Writes results/multiome/encode_check.json.
"""
import json

import anndata as ad_
import numpy as np
import pandas as pd
import torch

from scsteer import data as D
from scsteer.dictionaries import Dictionary
from scsteer.models import load_model

dev = "cuda"
RUNS = [("tcell_scgpt", 7), ("tcell_geneformer", 8), ("tcell_transcriptformer", 7), ("tcell_uce", 16)]
names = ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["diffmeans", "probe", "random", "random_cov"]
res = {}
for run, L in RUNS:
    x = np.load(f"results/acts/{run}/tok_L{L}.npy", mmap_mode="r")[:4096].astype(np.float32)
    xg = torch.from_numpy(x).to(dev)
    res[run] = {}
    for n in names:
        f = f"results/dicts/{run}/L{L}_token/{n}.pt"
        ref = Dictionary.from_state(torch.load(f, weights_only=False), device="cpu").encode(x)  # CPU reference
        d = Dictionary.from_state(torch.load(f, weights_only=False), device="cpu")
        mean = torch.from_numpy(np.asarray(d.mean, np.float32)).to(dev)
        with torch.no_grad():
            if d.sae is not None:
                got = d.sae.to(dev).eval().encode((xg - mean) / float(d.scale))
            else:
                got = (xg - mean) @ torch.from_numpy(np.asarray(d.enc_W, np.float32)).to(dev).T
        got = got.cpu().numpy()
        ref = np.asarray(ref)
        res[run][n] = dict(max_abs_diff=float(np.abs(ref - got).max()), max_abs_ref=float(np.abs(ref).max()),
                           active_set_mismatch=float(((ref != 0) != (got != 0)).mean()))
        print(run, n, res[run][n], flush=True)

rna = ad_.read_h5ad(D.PROCESSED / "multiome_tcell_rna.h5ad")
idx = pd.read_parquet("results/multiome/L7/obs.parquet")["adata_idx"].values
X = rna.X[idx].tocsr()
genes = list(rna.var_names)
m = load_model("scgpt", device=dev)
gok = np.asarray(m._gene_map(genes)) >= 0
tot, det = np.asarray(X.sum(0)).ravel(), np.asarray((X > 0).sum(0)).ravel()
res["scgpt_vocab_coverage"] = dict(n_genes=int(len(gok)), n_in_vocab=int(gok.sum()), frac_genes=float(gok.mean()),
                                   frac_counts=float(tot[gok].sum() / tot.sum()), frac_detections=float(det[gok].sum() / det.sum()),
                                   n_expressed_genes=int((det > 0).sum()), frac_expressed_genes=float(gok[det > 0].mean()))
print(res["scgpt_vocab_coverage"])
json.dump(res, open("results/multiome/encode_check.json", "w"), indent=1)
