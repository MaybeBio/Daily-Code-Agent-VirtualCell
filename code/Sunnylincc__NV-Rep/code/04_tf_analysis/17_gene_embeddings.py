"""Step 17 (Windows or WSL, nvrep environment). Gene embeddings for the graph model of step 18.

Why this step exists
  Step 18 is a graph attention network over a gene regulatory graph. Every node in that graph is
  a gene, and every node needs a vector of numbers describing it. Expression alone is a thin
  description, so each gene also carries an embedding, a fixed vector learned from large amounts
  of single cell data that places genes with similar behaviour near each other.

Two sources, same output format, so step 18 does not care which one you used.

  scgpt    The embedding is taken from the pretrained scGPT model, which is what your advisor
           asked for. scGPT stores one vector per gene in its token embedding table, so no
           fine tuning and no GPU are needed to read them out; the file is simply opened and the
           matrix is sliced. This is the preferred source.

  coexpr   No scGPT installation needed. The embedding is the principal components of the gene by
           pseudobulk expression matrix built from this dataset. It is a weaker description, but
           it lets you run step 18 today and swap in the scGPT vectors later without changing
           anything else.

Getting scGPT
  scGPT is at https://github.com/bowang-lab/scGPT and the pretrained checkpoint links are in its
  README, under Pretrained scGPT Model Zoo. Download the whole-human checkpoint folder, which
  contains vocab.json, args.json and best_model.pt, and point --ckpt at that folder.

      pip install scgpt                  # only needed for the scgpt source
      python 17_gene_embeddings.py scgpt --ckpt path/to/scGPT_human

  Reading the token embedding table needs torch but not flash-attn and not a GPU, so this works
  on Windows. If the scgpt package will not install, the script still works, because it reads
  vocab.json and best_model.pt directly with torch and json.

  One caveat to state in the paper. The public scGPT checkpoints are trained on human data, so
  the vocabulary holds human symbols. Mouse symbols are matched by upper casing, which is correct
  for the large majority of one to one orthologues and is what other mouse studies using scGPT
  do, but it is an approximation and genes with no match are reported and fall back to a zero
  vector plus their expression features.

Outputs (data/processed/embeddings/)
    gene_embeddings_<source>.npz      symbols, matrix (genes x d), source, matched flag
    gene_embeddings_<source>.csv      the same, readable, for checking

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 17_gene_embeddings.py coexpr
    python 17_gene_embeddings.py scgpt --ckpt path/to/scGPT_human
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
OUT = PROC / "embeddings"
TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
N_PC = 64                      # width of the coexpr embedding
MIN_CELLS_TYPE = 20
N_BOOT = 8                     # bootstrap pseudobulk replicates per type and timepoint
MIN_BOOT_CELLS = 10            # below this a type at a timepoint is too small to resample

ap = argparse.ArgumentParser()
ap.add_argument("source", choices=["scgpt", "coexpr"])
ap.add_argument("--ckpt", default="", help="scGPT checkpoint folder (vocab.json, best_model.pt)")
ap.add_argument("--root", default=str(ROOT))
ap.add_argument("--tag", default="",
                help="suffix for the output name, so two checkpoints can be kept side by side. "
                     "--tag brain writes gene_embeddings_scgpt_brain.npz")
A = ap.parse_args()
NAME = A.source + (f"_{A.tag}" if A.tag else "")
ROOT = Path(A.root)
DATA, PROC = ROOT / "data", ROOT / "data" / "processed"
OUT = PROC / "embeddings"
OUT.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------- gene universe and pseudobulk
# Both sources need to know which genes to describe, and coexpr needs the pseudobulk matrix, so
# the data is read once either way. Pseudobulk means the average over the cells of one type at
# one timepoint, which is small enough to hold in memory for every type at once.
print("[1] reading the time course")
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cell2type = lab.set_index("cell")["type"]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
keep = list(cnt.index[cnt["control"] >= MIN_CELLS_TYPE]) if "control" in cnt else list(cnt.index)

means, pcts, cells_n = {}, {}, {}
boot_rows, boot_meta = [], []
rng = np.random.default_rng(0)
for f in sorted((DATA / "h5ad").glob("GSE137398_ONCRGCs_*.h5ad")):
    x = ad.read_h5ad(f)
    tp = str(x.obs["timepoint"].iloc[0])
    x.obs["type"] = cell2type.reindex(x.obs_names).values
    x = x[x.obs["type"].isin(keep)].copy()
    if not sparse.issparse(x.X):
        x.X = sparse.csr_matrix(x.X)
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    ty = x.obs["type"].astype(str).to_numpy()
    M = x.X
    for t in pd.unique(ty):
        m = ty == t
        sub = M[m]
        means[(t, tp)] = pd.Series(np.asarray(sub.mean(0)).ravel(), index=x.var_names)
        pcts[(t, tp)] = pd.Series(np.asarray((sub > 0).mean(0)).ravel(), index=x.var_names)
        cells_n[(t, tp)] = int(m.sum())
        # Bootstrap replicates. The graph model of step 18 needs many examples, and one average
        # per type and timepoint gives only a few hundred. Resampling the cells of a type with
        # replacement gives several views of the same biology, which is how the number of
        # training examples is raised without inventing data.
        if sub.shape[0] >= MIN_BOOT_CELLS:
            for b in range(N_BOOT):
                sel = rng.integers(0, sub.shape[0], sub.shape[0])
                s2 = sub[sel]
                boot_rows.append(pd.Series(np.asarray(s2.mean(0)).ravel().astype(np.float32),
                                           index=x.var_names))
                boot_meta.append({"type": t, "timepoint": tp, "rep": b, "n_cells": int(sub.shape[0])})
    print(f"    {tp:8s} {x.n_obs:6,d} cells")
    del x, M

mean_df = pd.DataFrame(means)                    # genes x (type, timepoint)
pct_df = pd.DataFrame(pcts)
# A gene is in the universe if it is detected in at least 5% of the cells of at least one type at
# at least one timepoint. Genes below that carry no usable signal and only enlarge the graph.
universe = pct_df.index[(pct_df >= 0.05).any(axis=1)]
print(f"    {len(universe):,} of {len(pct_df):,} genes detected in 5% of cells somewhere")

mean_df = mean_df.loc[universe]
pct_df = pct_df.loc[universe]
pd.Series(cells_n).rename("n_cells").to_csv(PROC / "pseudobulk_n_cells.csv")
mean_df.to_csv(PROC / "pseudobulk_mean.csv.gz")
pct_df.to_csv(PROC / "pseudobulk_pct.csv.gz")
print(f"    wrote pseudobulk tables, {mean_df.shape[1]} type-timepoint columns")

# Each file is reindexed onto the shared universe, so a timepoint whose gene list differs
# slightly cannot shift the columns.
B = (pd.DataFrame(boot_rows).reindex(columns=universe).fillna(0.0).to_numpy(np.float16)
     if boot_rows else np.zeros((0, len(universe)), np.float16))
np.savez_compressed(PROC / "pseudobulk_bootstrap.npz",
                    matrix=B, genes=np.array(list(universe), object))
pd.DataFrame(boot_meta).to_csv(PROC / "pseudobulk_bootstrap_meta.csv", index=False)
print(f"    wrote {B.shape[0]:,} bootstrap pseudobulk replicates")

# ---------------------------------------------------------------- embeddings
syms = list(universe)
matched = np.ones(len(syms), bool)

if A.source == "coexpr":
    print(f"[2] coexpr embedding, {N_PC} principal components of the gene by pseudobulk matrix")
    X = mean_df.to_numpy(float)
    X = X - X.mean(1, keepdims=True)
    sd = X.std(1, keepdims=True)
    X = X / np.where(sd > 0, sd, 1.0)
    k = min(N_PC, min(X.shape) - 1)
    U, S, _ = np.linalg.svd(X, full_matrices=False)
    E = U[:, :k] * S[:k]
    E = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)
else:
    ck = Path(A.ckpt)
    if not ck.exists():
        raise SystemExit("pass --ckpt pointing at the scGPT checkpoint folder")
    vf = ck / "vocab.json"
    mf = next((p for p in (ck / "best_model.pt", ck / "model.pt") if p.exists()), None)
    if not vf.exists() or mf is None:
        raise SystemExit(f"{ck} must contain vocab.json and best_model.pt")
    import torch

    vocab = json.loads(vf.read_text())
    if isinstance(vocab, dict) and "stoi" in vocab:
        vocab = vocab["stoi"]
    sd_ = torch.load(mf, map_location="cpu", weights_only=False)
    sd_ = sd_.get("model_state_dict", sd_) if isinstance(sd_, dict) else sd_
    # The gene token table is the only 2-D parameter whose first dimension equals the vocabulary.
    cand = [(k, v) for k, v in sd_.items()
            if hasattr(v, "ndim") and v.ndim == 2 and v.shape[0] == len(vocab)]
    pref = [kv for kv in cand if "encoder.embedding.weight" in kv[0]] or \
           [kv for kv in cand if "embedding" in kv[0]] or cand
    if not pref:
        raise SystemExit("no gene embedding table found in the checkpoint")
    key, W = pref[0]
    W = W.detach().float().numpy()
    print(f"[2] scGPT embedding from {key}, vocabulary {W.shape[0]:,}, width {W.shape[1]}")
    # Mouse symbol to human vocabulary: exact, then upper case, then unmatched.
    idx = []
    for s in syms:
        j = vocab.get(s, vocab.get(s.upper(), None))
        idx.append(-1 if j is None else int(j))
    idx = np.array(idx)
    matched = idx >= 0
    E = np.zeros((len(syms), W.shape[1]), np.float32)
    E[matched] = W[idx[matched]]
    E = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)
    print(f"    matched {matched.sum():,} of {len(syms):,} genes; "
          f"{(~matched).sum():,} have no entry and keep a zero vector")
    miss = pd.Series(np.array(syms)[~matched])
    miss.to_csv(OUT / "scgpt_unmatched_genes.csv", index=False, header=["symbol"])

np.savez_compressed(OUT / f"gene_embeddings_{NAME}.npz",
                    symbols=np.array(syms, object), matrix=E.astype(np.float32),
                    matched=matched, source=A.source)
pd.DataFrame(E, index=syms).to_csv(OUT / f"gene_embeddings_{NAME}.csv.gz")
print(f"[3] wrote gene_embeddings_{NAME}.npz, {E.shape[0]:,} genes x {E.shape[1]} dimensions")
print(f"    {OUT}")
